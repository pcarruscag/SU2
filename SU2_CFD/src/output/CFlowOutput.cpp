/*!
 * \file CFlowOutput.cpp
 * \brief Common functions for flow output.
 * \author R. Sanchez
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

#include <sstream>
#include <string>
#include <sstream>
#include <iomanip>

#include "../../include/output/CFlowOutput.hpp"

#include "../../../Common/include/geometry/CGeometry.hpp"
#include "../../../Common/include/adt/CADTPointsOnlyClass.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../include/solvers/CSolver.hpp"
#include "../../include/variables/CPrimitiveIndices.hpp"
#include "../../include/fluid/CCoolProp.hpp"

CFlowOutput::CFlowOutput(const CConfig* config, unsigned short nDim, bool valFemOutput)
    : CFVMOutput(config, nDim, valFemOutput), lastInnerIter(curInnerIter) {}

// The "AddHistoryOutput(" must not be split over multiple lines to ensure proper python parsing
// clang-format off
void CFlowOutput::AddAnalyzeSurfaceOutput(const CConfig *config){

  /// DESCRIPTION: Average mass flow
  AddHistoryOutput("SURFACE_MASSFLOW",         "Avg_Massflow",              ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF", "Total average mass flow on all markers set in MARKER_ANALYZE", HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Average Mach number
  AddHistoryOutput("SURFACE_MACH",             "Avg_Mach",                  ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF", "Total average mach number on all markers set in MARKER_ANALYZE", HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Average Temperature
  AddHistoryOutput("SURFACE_STATIC_TEMPERATURE","Avg_Temp",                 ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF", "Total average temperature on all markers set in MARKER_ANALYZE", HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Average Pressure
  AddHistoryOutput("SURFACE_STATIC_PRESSURE",  "Avg_Press",                 ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF", "Total average pressure on all markers set in MARKER_ANALYZE", HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Average Density
  AddHistoryOutput("AVG_DENSITY",              "Avg_Density",               ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF", "Total average density on all markers set in MARKER_ANALYZE", HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Average Enthalpy
  AddHistoryOutput("AVG_ENTHALPY",             "Avg_Enthalpy",              ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF", "Total average enthalpy on all markers set in MARKER_ANALYZE", HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Average velocity in normal direction of the surface
  AddHistoryOutput("AVG_NORMALVEL",            "Avg_NormalVel",             ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF", "Total average normal velocity on all markers set in MARKER_ANALYZE", HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Flow uniformity
  AddHistoryOutput("SURFACE_UNIFORMITY",       "Uniformity",                ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF", "Total flow uniformity on all markers set in MARKER_ANALYZE", HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Secondary strength
  AddHistoryOutput("SURFACE_SECONDARY",        "Secondary_Strength",        ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF", "Total secondary strength on all markers set in MARKER_ANALYZE", HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Momentum distortion
  AddHistoryOutput("SURFACE_MOM_DISTORTION",   "Momentum_Distortion",       ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF", "Total momentum distortion on all markers set in MARKER_ANALYZE", HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Secondary over uniformity
  AddHistoryOutput("SURFACE_SECOND_OVER_UNIFORM","Secondary_Over_Uniformity",ScreenOutputFormat::SCIENTIFIC,"FLOW_COEFF", "Total secondary over uniformity on all markers set in MARKER_ANALYZE", HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Average total temperature
  AddHistoryOutput("SURFACE_TOTAL_TEMPERATURE","Avg_TotalTemp",             ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF", "Total average total temperature all markers set in MARKER_ANALYZE", HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Average total pressure
  AddHistoryOutput("SURFACE_TOTAL_PRESSURE",   "Avg_TotalPress",            ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF", "Total average total pressure on all markers set in MARKER_ANALYZE", HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Pressure drop
  if (config->GetnMarkerAnalyze() >= 2) {
    AddHistoryOutput("SURFACE_PRESSURE_DROP",    "Pressure_Drop",             ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF", "Total pressure drop on all markers set in MARKER_ANALYZE", HistoryFieldType::COEFFICIENT);
  } else if (rank == MASTER_NODE) {
    cout << "\nWARNING: SURFACE_PRESSURE_DROP can only be computed for at least 2 surfaces (outlet, inlet, ...)\n" << endl;
  }
  if (config->GetKindSpeciesModel() == SpeciesModel::SPECIES_TRANSPORT) {
    /// DESCRIPTION: Average Species
    for (unsigned short iVar = 0; iVar < config->GetnSpecies(); iVar++) {
      AddHistoryOutput("SURFACE_SPECIES_" + config->GetSpeciesLabel(iVar), "Avg_Species_" + config->GetSpeciesLabel(iVar), ScreenOutputFormat::FIXED, "SPECIES_COEFF", "Total average species " + config->GetSpeciesLabel(iVar) + " on all markers set in MARKER_ANALYZE", HistoryFieldType::COEFFICIENT);
    }
    /// DESCRIPTION: Species Variance
    AddHistoryOutput("SURFACE_SPECIES_VARIANCE", "Species_Variance", ScreenOutputFormat::SCIENTIFIC, "SPECIES_COEFF", "Total species variance, measure for mixing quality. On all markers set in MARKER_ANALYZE", HistoryFieldType::COEFFICIENT);
  }
  /// END_GROUP

  /// BEGIN_GROUP: AERO_COEFF_SURF, DESCRIPTION: Surface values on non-solid markers.
  vector<string> markerAnalyze;
  for (unsigned short iMarkerAnalyze = 0; iMarkerAnalyze < config->GetnMarkerAnalyze(); iMarkerAnalyze++){
    markerAnalyze.push_back(config->GetMarkerAnalyzeTagBound(iMarkerAnalyze));
  }

  /// DESCRIPTION: Average mass flow
  AddHistoryOutputPerSurface("SURFACE_MASSFLOW",         "Avg_Massflow",              ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF_SURF", markerAnalyze, HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Average Mach number
  AddHistoryOutputPerSurface("SURFACE_MACH",             "Avg_Mach",                  ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF_SURF", markerAnalyze, HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Average Temperature
  AddHistoryOutputPerSurface("SURFACE_STATIC_TEMPERATURE","Avg_Temp",                 ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF_SURF", markerAnalyze, HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Average Pressure
  AddHistoryOutputPerSurface("SURFACE_STATIC_PRESSURE",  "Avg_Press",                 ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF_SURF", markerAnalyze, HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Average Density
  AddHistoryOutputPerSurface("AVG_DENSITY",              "Avg_Density",               ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF_SURF", markerAnalyze, HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Average Enthalpy
  AddHistoryOutputPerSurface("AVG_ENTHALPY",             "Avg_Enthalpy",              ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF_SURF", markerAnalyze, HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Average velocity in normal direction of the surface
  AddHistoryOutputPerSurface("AVG_NORMALVEL",            "Avg_NormalVel",             ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF_SURF", markerAnalyze, HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Flow uniformity
  AddHistoryOutputPerSurface("SURFACE_UNIFORMITY",       "Uniformity",                ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF_SURF", markerAnalyze, HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Secondary strength
  AddHistoryOutputPerSurface("SURFACE_SECONDARY",        "Secondary_Strength",        ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF_SURF", markerAnalyze, HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Momentum distortion
  AddHistoryOutputPerSurface("SURFACE_MOM_DISTORTION",   "Momentum_Distortion",       ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF_SURF", markerAnalyze, HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Secondary over uniformity
  AddHistoryOutputPerSurface("SURFACE_SECOND_OVER_UNIFORM","Secondary_Over_Uniformity",ScreenOutputFormat::SCIENTIFIC,"FLOW_COEFF_SURF", markerAnalyze, HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Average total temperature
  AddHistoryOutputPerSurface("SURFACE_TOTAL_TEMPERATURE","Avg_TotalTemp",             ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF_SURF", markerAnalyze, HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Average total pressure
  AddHistoryOutputPerSurface("SURFACE_TOTAL_PRESSURE",   "Avg_TotalPress",            ScreenOutputFormat::SCIENTIFIC, "FLOW_COEFF_SURF", markerAnalyze, HistoryFieldType::COEFFICIENT);
  if (config->GetKindSpeciesModel() == SpeciesModel::SPECIES_TRANSPORT) {
    /// DESCRIPTION: Average Species
    for (unsigned short iVar = 0; iVar < config->GetnSpecies(); iVar++) {
      AddHistoryOutputPerSurface("SURFACE_SPECIES_" + config->GetSpeciesLabel(iVar), "Avg_Species_" + config->GetSpeciesLabel(iVar), ScreenOutputFormat::FIXED, "SPECIES_COEFF_SURF", markerAnalyze, HistoryFieldType::COEFFICIENT);
    }
    /// DESCRIPTION: Species Variance
    AddHistoryOutputPerSurface("SURFACE_SPECIES_VARIANCE", "Species_Variance", ScreenOutputFormat::SCIENTIFIC, "SPECIES_COEFF_SURF", markerAnalyze, HistoryFieldType::COEFFICIENT);
  }
}
// clang-format on

void CFlowOutput::SetAnalyzeSurface(const CSolver* const* solver, const CGeometry* geometry, CConfig* config,
                                    bool output) {
  unsigned short iDim, iMarker, iMarkerAnalyze;
  unsigned long iVertex, iPoint;
  su2double mach = 0.0, pressure, temperature = 0.0, totalPressure = 0.0, totalTemperature = 0.0, enthalpy,
            velocity[3] = {0.0}, tangVel[3], auxVector[3], velocity2, massFlow, density, area, soundSpeed, vn, vn2,
            vtang2, weight = 1.0;

  const su2double gasConstant = config->GetGasConstantND();
  const su2double gamma = config->GetGamma();
  const unsigned short nMarker = config->GetnMarkerAll();
  const unsigned short nDim = geometry->GetnDim();
  const unsigned short kindAverage = config->GetKindAverage();

  const bool compressible = config->GetKindRegime() == EnumRegime::COMPRESSIBLE;
  const bool incompressible = config->GetKindRegime() == EnumRegime::INCOMPRESSIBLE;
  const bool energy = config->GetEnergyEquation();
  const bool streamwisePeriodic = (config->GetKindStreamwisePeriodic() != EnumStreamwisePeriodic::NONE);
  const bool species = config->GetKindSpeciesModel() == SpeciesModel::SPECIES_TRANSPORT;
  const auto nSpecies = config->GetnSpecies();

  const bool axisymmetric = config->GetAxisymmetric();
  const unsigned short nMarkerAnalyze = config->GetnMarkerAnalyze();

  const auto flowNodes = solver[FLOW_SOL]->GetNodes();
  const CVariable* speciesNodes = species ? solver[SPECIES_SOL]->GetNodes() : nullptr;

  vector<su2double> surfaceMassFlow(nMarker, 0.0);
  vector<su2double> surfaceMach(nMarker, 0.0);
  vector<su2double> surfaceTemperature(nMarker, 0.0);
  vector<su2double> surfaceDensity(nMarker, 0.0);
  vector<su2double> surfaceEnthalpy(nMarker, 0.0);
  vector<su2double> surfaceNormalVelocity(nMarker, 0.0);
  vector<su2double> surfaceStreamVelocity2(nMarker, 0.0);
  vector<su2double> surfaceTransvVelocity2(nMarker, 0.0);
  vector<su2double> surfacePressure(nMarker, 0.0);
  vector<su2double> surfaceTotalTemperature(nMarker, 0.0);
  vector<su2double> surfaceTotalPressure(nMarker, 0.0);
  vector<su2double> surfaceVelocityIdeal(nMarker, 0.0);
  vector<su2double> surfaceArea(nMarker, 0.0);
  vector<su2double> surfaceMassFlowAbs(nMarker, 0.0);
  su2activematrix surfaceSpecies(nMarker, nSpecies);
  surfaceSpecies = su2double(0.0);

  su2double totSurfaceMassFlow = 0.0;
  su2double totSurfaceMach = 0.0;
  su2double totSurfaceTemperature = 0.0;
  su2double totSurfaceDensity = 0.0;
  su2double totSurfaceEnthalpy = 0.0;
  su2double totSurfaceNormalVelocity = 0.0;
  su2double totSurfaceStreamVelocity2 = 0.0;
  su2double totSurfaceTransvVelocity2 = 0.0;
  su2double totSurfacePressure = 0.0;
  su2double totSurfaceTotalTemperature = 0.0;
  su2double totSurfaceTotalPressure = 0.0;
  su2double totMomentumDistortion = 0.0;
  su2double totSecondOverUniformity = 0.0;
  vector<su2double> totSurfaceSpecies(nSpecies, 0.0);

  /*--- Compute the numerical fan face mach number, and the total area of the inflow ---*/

  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    if (config->GetMarkerAllAnalyze(iMarker) == YES) {
      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        if (geometry->nodes->GetDomain(iPoint)) {
          geometry->vertex[iMarker][iVertex]->GetNormal(auxVector);

          const su2double axiFactor = GetAxiFactor(axisymmetric, *geometry->nodes, iPoint, iMarker);

          density = flowNodes->GetDensity(iPoint);
          velocity2 = 0.0;
          area = 0.0;
          massFlow = 0.0;
          vn = 0.0;
          vtang2 = 0.0;

          for (iDim = 0; iDim < nDim; iDim++) {
            area += (auxVector[iDim] * axiFactor) * (auxVector[iDim] * axiFactor);
            velocity[iDim] = flowNodes->GetVelocity(iPoint, iDim);
            velocity2 += velocity[iDim] * velocity[iDim];
            vn += velocity[iDim] * auxVector[iDim] * axiFactor;
            massFlow += auxVector[iDim] * axiFactor * density * velocity[iDim];
          }

          area = sqrt(area);
          if (axiFactor == 0.0)
            vn = 0.0;
          else
            vn /= area;
          vn2 = vn * vn;
          pressure = flowNodes->GetPressure(iPoint);
          /*--- Use recovered pressure here as pressure difference between in and outlet is zero otherwise  ---*/
          if (streamwisePeriodic) pressure = flowNodes->GetStreamwisePeriodicRecoveredPressure(iPoint);
          soundSpeed = flowNodes->GetSoundSpeed(iPoint);

          for (iDim = 0; iDim < nDim; iDim++) {
            tangVel[iDim] = velocity[iDim] - vn * auxVector[iDim] * axiFactor / area;
            vtang2 += tangVel[iDim] * tangVel[iDim];
          }

          if (incompressible) {
            if (config->GetVariableDensityModel()) {
              mach = sqrt(flowNodes->GetVelocity2(iPoint)) /
                     sqrt(flowNodes->GetSpecificHeatCp(iPoint) * config->GetPressureThermodynamicND() /
                          (flowNodes->GetSpecificHeatCv(iPoint) * flowNodes->GetDensity(iPoint)));
            } else {
              mach = sqrt(flowNodes->GetVelocity2(iPoint)) /
                     sqrt(config->GetBulkModulus() / (flowNodes->GetDensity(iPoint)));
            }
            temperature = flowNodes->GetTemperature(iPoint);
            enthalpy = flowNodes->GetEnthalpy(iPoint);
            totalTemperature = temperature + 0.5 * velocity2 / flowNodes->GetSpecificHeatCp(iPoint);
            totalPressure = pressure + 0.5 * density * velocity2;
          } else {
            mach = sqrt(velocity2) / soundSpeed;
            temperature = pressure / (gasConstant * density);
            enthalpy = flowNodes->GetEnthalpy(iPoint);
            totalTemperature = temperature * (1.0 + mach * mach * 0.5 * (gamma - 1.0));
            totalPressure = pressure * pow(1.0 + mach * mach * 0.5 * (gamma - 1.0), gamma / (gamma - 1.0));
          }

          /*--- Compute the mass surfaceMassFlow ---*/

          surfaceArea[iMarker] += area;
          surfaceMassFlow[iMarker] += massFlow;
          surfaceMassFlowAbs[iMarker] += abs(massFlow);

          if (kindAverage == AVERAGE_MASSFLUX)
            weight = abs(massFlow);
          else if (kindAverage == AVERAGE_AREA)
            weight = abs(area);
          else
            weight = 1.0;

          surfaceMach[iMarker] += mach * weight;
          surfaceTemperature[iMarker] += temperature * weight;
          surfaceDensity[iMarker] += density * weight;
          surfaceEnthalpy[iMarker] += enthalpy * weight;
          surfaceNormalVelocity[iMarker] += vn * weight;
          surfacePressure[iMarker] += pressure * weight;
          surfaceTotalTemperature[iMarker] += totalTemperature * weight;
          surfaceTotalPressure[iMarker] += totalPressure * weight;
          if (species)
            for (unsigned short iVar = 0; iVar < nSpecies; iVar++)
              surfaceSpecies(iMarker, iVar) += speciesNodes->GetSolution(iPoint, iVar) * weight;

          /*--- For now, always used the area to weight the uniformities. ---*/

          weight = abs(area);

          surfaceStreamVelocity2[iMarker] += vn2 * weight;
          surfaceTransvVelocity2[iMarker] += vtang2 * weight;
        }
      }
    }
  }

  /*--- Copy to the appropriate structure ---*/

  vector<su2double> surfaceMassFlowLocal(nMarkerAnalyze, 0.0);
  vector<su2double> surfaceMachLocal(nMarkerAnalyze, 0.0);
  vector<su2double> surfaceTemperatureLocal(nMarkerAnalyze, 0.0);
  vector<su2double> surfaceDensityLocal(nMarkerAnalyze, 0.0);
  vector<su2double> surfaceEnthalpyLocal(nMarkerAnalyze, 0.0);
  vector<su2double> surfaceNormalVelocityLocal(nMarkerAnalyze, 0.0);
  vector<su2double> surfaceStreamVelocity2Local(nMarkerAnalyze, 0.0);
  vector<su2double> surfaceTransvVelocity2Local(nMarkerAnalyze, 0.0);
  vector<su2double> surfacePressureLocal(nMarkerAnalyze, 0.0);
  vector<su2double> surfaceTotalTemperatureLocal(nMarkerAnalyze, 0.0);
  vector<su2double> surfaceTotalPressureLocal(nMarkerAnalyze, 0.0);
  vector<su2double> surfaceAreaLocal(nMarkerAnalyze, 0.0);
  vector<su2double> surfaceMassFlowAbsLocal(nMarkerAnalyze, 0.0);
  su2activematrix surfaceSpeciesLocal(nMarkerAnalyze, nSpecies);
  surfaceSpeciesLocal = su2double(0.0);

  vector<su2double> surfaceMassFlowTotal(nMarkerAnalyze, 0.0);
  vector<su2double> surfaceMachTotal(nMarkerAnalyze, 0.0);
  vector<su2double> surfaceTemperatureTotal(nMarkerAnalyze, 0.0);
  vector<su2double> surfaceDensityTotal(nMarkerAnalyze, 0.0);
  vector<su2double> surfaceEnthalpyTotal(nMarkerAnalyze, 0.0);
  vector<su2double> surfaceNormalVelocityTotal(nMarkerAnalyze, 0.0);
  vector<su2double> surfaceStreamVelocity2Total(nMarkerAnalyze, 0.0);
  vector<su2double> surfaceTransvVelocity2Total(nMarkerAnalyze, 0.0);
  vector<su2double> surfacePressureTotal(nMarkerAnalyze, 0.0);
  vector<su2double> surfaceTotalTemperatureTotal(nMarkerAnalyze, 0.0);
  vector<su2double> surfaceTotalPressureTotal(nMarkerAnalyze, 0.0);
  vector<su2double> surfaceAreaTotal(nMarkerAnalyze, 0.0);
  vector<su2double> surfaceMassFlowAbsTotal(nMarkerAnalyze, 0.0);
  su2activematrix surfaceSpeciesTotal(nMarkerAnalyze, nSpecies);
  surfaceSpeciesTotal = su2double(0.0);

  vector<su2double> surfaceMomentumDistortionTotal(nMarkerAnalyze, 0.0);

  /*--- Compute the numerical fan face mach number, mach number, temperature and the total area ---*/

  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    if (config->GetMarkerAllAnalyze(iMarker) == YES) {
      for (iMarkerAnalyze = 0; iMarkerAnalyze < nMarkerAnalyze; iMarkerAnalyze++) {
        /*--- Add the surfaceMassFlow, and surfaceArea to the particular boundary ---*/

        if (config->GetMarkerAllTagBound(iMarker) == config->GetMarkerAnalyzeTagBound(iMarkerAnalyze)) {
          surfaceMassFlowLocal[iMarkerAnalyze] += surfaceMassFlow[iMarker];
          surfaceMachLocal[iMarkerAnalyze] += surfaceMach[iMarker];
          surfaceTemperatureLocal[iMarkerAnalyze] += surfaceTemperature[iMarker];
          surfaceDensityLocal[iMarkerAnalyze] += surfaceDensity[iMarker];
          surfaceEnthalpyLocal[iMarkerAnalyze] += surfaceEnthalpy[iMarker];
          surfaceNormalVelocityLocal[iMarkerAnalyze] += surfaceNormalVelocity[iMarker];
          surfaceStreamVelocity2Local[iMarkerAnalyze] += surfaceStreamVelocity2[iMarker];
          surfaceTransvVelocity2Local[iMarkerAnalyze] += surfaceTransvVelocity2[iMarker];
          surfacePressureLocal[iMarkerAnalyze] += surfacePressure[iMarker];
          surfaceTotalTemperatureLocal[iMarkerAnalyze] += surfaceTotalTemperature[iMarker];
          surfaceTotalPressureLocal[iMarkerAnalyze] += surfaceTotalPressure[iMarker];
          surfaceAreaLocal[iMarkerAnalyze] += surfaceArea[iMarker];
          surfaceMassFlowAbsLocal[iMarkerAnalyze] += surfaceMassFlowAbs[iMarker];
          for (unsigned short iVar = 0; iVar < nSpecies; iVar++)
            surfaceSpeciesLocal(iMarkerAnalyze, iVar) += surfaceSpecies(iMarker, iVar);
        }
      }
    }
  }

  auto allreduce = [](const vector<su2double>& src, vector<su2double>& dst) {
    SU2_MPI::Allreduce(src.data(), dst.data(), src.size(), MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  };

  auto allreduceSu2activematrix = [](const su2activematrix& src, su2activematrix& dst) {
    SU2_MPI::Allreduce(src.data(), dst.data(), src.size(), MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  };

  allreduce(surfaceMassFlowLocal, surfaceMassFlowTotal);
  allreduce(surfaceMachLocal, surfaceMachTotal);
  allreduce(surfaceTemperatureLocal, surfaceTemperatureTotal);
  allreduce(surfaceDensityLocal, surfaceDensityTotal);
  allreduce(surfaceEnthalpyLocal, surfaceEnthalpyTotal);
  allreduce(surfaceNormalVelocityLocal, surfaceNormalVelocityTotal);
  allreduce(surfaceStreamVelocity2Local, surfaceStreamVelocity2Total);
  allreduce(surfaceTransvVelocity2Local, surfaceTransvVelocity2Total);
  allreduce(surfacePressureLocal, surfacePressureTotal);
  allreduce(surfaceTotalTemperatureLocal, surfaceTotalTemperatureTotal);
  allreduce(surfaceTotalPressureLocal, surfaceTotalPressureTotal);
  allreduce(surfaceAreaLocal, surfaceAreaTotal);
  allreduce(surfaceMassFlowAbsLocal, surfaceMassFlowAbsTotal);
  allreduceSu2activematrix(surfaceSpeciesLocal, surfaceSpeciesTotal);

  /*--- Compute the value of surfaceAreaTotal, and surfacePressureTotal, and
   set the value in the config structure for future use ---*/

  for (iMarkerAnalyze = 0; iMarkerAnalyze < nMarkerAnalyze; iMarkerAnalyze++) {
    if (kindAverage == AVERAGE_MASSFLUX)
      weight = surfaceMassFlowAbsTotal[iMarkerAnalyze];
    else if (kindAverage == AVERAGE_AREA)
      weight = abs(surfaceAreaTotal[iMarkerAnalyze]);
    else
      weight = 1.0;

    if (weight != 0.0) {
      surfaceMachTotal[iMarkerAnalyze] /= weight;
      surfaceTemperatureTotal[iMarkerAnalyze] /= weight;
      surfaceDensityTotal[iMarkerAnalyze] /= weight;
      surfaceEnthalpyTotal[iMarkerAnalyze] /= weight;
      surfaceNormalVelocityTotal[iMarkerAnalyze] /= weight;
      surfacePressureTotal[iMarkerAnalyze] /= weight;
      surfaceTotalTemperatureTotal[iMarkerAnalyze] /= weight;
      surfaceTotalPressureTotal[iMarkerAnalyze] /= weight;
      for (unsigned short iVar = 0; iVar < nSpecies; iVar++) surfaceSpeciesTotal(iMarkerAnalyze, iVar) /= weight;
    } else {
      surfaceMachTotal[iMarkerAnalyze] = 0.0;
      surfaceTemperatureTotal[iMarkerAnalyze] = 0.0;
      surfaceDensityTotal[iMarkerAnalyze] = 0.0;
      surfaceEnthalpyTotal[iMarkerAnalyze] = 0.0;
      surfaceNormalVelocityTotal[iMarkerAnalyze] = 0.0;
      surfacePressureTotal[iMarkerAnalyze] = 0.0;
      surfaceTotalTemperatureTotal[iMarkerAnalyze] = 0.0;
      surfaceTotalPressureTotal[iMarkerAnalyze] = 0.0;
      for (unsigned short iVar = 0; iVar < nSpecies; iVar++) surfaceSpeciesTotal(iMarkerAnalyze, iVar) = 0.0;
    }

    /*--- Compute flow uniformity parameters separately (always area for now). ---*/

    area = fabs(surfaceAreaTotal[iMarkerAnalyze]);

    /*--- The definitions for Distortion and uniformity Parameters are taken as defined by Banko, Andrew J., et al. in
    section 3.2 of https://www.sciencedirect.com/science/article/pii/S0142727X16301412 ------*/

    if (area != 0.0) {
      surfaceMomentumDistortionTotal[iMarkerAnalyze] =
          surfaceStreamVelocity2Total[iMarkerAnalyze] /
              (surfaceNormalVelocityTotal[iMarkerAnalyze] * surfaceNormalVelocityTotal[iMarkerAnalyze] * area) -
          1.0;
      surfaceStreamVelocity2Total[iMarkerAnalyze] /= area;
      surfaceTransvVelocity2Total[iMarkerAnalyze] /= area;
    } else {
      surfaceMomentumDistortionTotal[iMarkerAnalyze] = 0.0;
      surfaceStreamVelocity2Total[iMarkerAnalyze] = 0.0;
      surfaceTransvVelocity2Total[iMarkerAnalyze] = 0.0;
    }
  }

  for (iMarkerAnalyze = 0; iMarkerAnalyze < nMarkerAnalyze; iMarkerAnalyze++) {
    su2double massFlow = surfaceMassFlowTotal[iMarkerAnalyze] * config->GetDensityRef() * config->GetVelocityRef();
    if (usUnits) massFlow *= 32.174;
    SetHistoryOutputPerSurfaceValue("SURFACE_MASSFLOW", massFlow, iMarkerAnalyze);
    totSurfaceMassFlow += massFlow;
    config->SetSurfaceMassFlow(iMarkerAnalyze, massFlow);

    su2double mach = surfaceMachTotal[iMarkerAnalyze];
    SetHistoryOutputPerSurfaceValue("SURFACE_MACH", mach, iMarkerAnalyze);
    totSurfaceMach += mach;
    config->SetSurfaceMach(iMarkerAnalyze, mach);

    su2double temperature = surfaceTemperatureTotal[iMarkerAnalyze] * config->GetTemperatureRef();
    SetHistoryOutputPerSurfaceValue("SURFACE_STATIC_TEMPERATURE", temperature, iMarkerAnalyze);
    totSurfaceTemperature += temperature;
    config->SetSurfaceTemperature(iMarkerAnalyze, temperature);

    su2double pressure = surfacePressureTotal[iMarkerAnalyze] * config->GetPressureRef();
    SetHistoryOutputPerSurfaceValue("SURFACE_STATIC_PRESSURE", pressure, iMarkerAnalyze);
    totSurfacePressure += pressure;
    config->SetSurfacePressure(iMarkerAnalyze, pressure);

    su2double density = surfaceDensityTotal[iMarkerAnalyze] * config->GetDensityRef();
    SetHistoryOutputPerSurfaceValue("AVG_DENSITY", density, iMarkerAnalyze);
    totSurfaceDensity += density;
    config->SetSurfaceDensity(iMarkerAnalyze, density);

    su2double enthalpy = surfaceEnthalpyTotal[iMarkerAnalyze];
    SetHistoryOutputPerSurfaceValue("AVG_ENTHALPY", enthalpy, iMarkerAnalyze);
    totSurfaceEnthalpy += enthalpy;
    config->SetSurfaceEnthalpy(iMarkerAnalyze, enthalpy);

    su2double normalVelocity = surfaceNormalVelocityTotal[iMarkerAnalyze] * config->GetVelocityRef();
    SetHistoryOutputPerSurfaceValue("AVG_NORMALVEL", normalVelocity, iMarkerAnalyze);
    totSurfaceNormalVelocity += normalVelocity;
    config->SetSurfaceNormalVelocity(iMarkerAnalyze, normalVelocity);

    su2double uniformity = sqrt(surfaceStreamVelocity2Total[iMarkerAnalyze]) * config->GetVelocityRef();
    SetHistoryOutputPerSurfaceValue("SURFACE_UNIFORMITY", uniformity, iMarkerAnalyze);
    totSurfaceStreamVelocity2 += uniformity;
    config->SetSurfaceUniformity(iMarkerAnalyze, uniformity);

    su2double secondaryStrength = sqrt(surfaceTransvVelocity2Total[iMarkerAnalyze]) * config->GetVelocityRef();
    SetHistoryOutputPerSurfaceValue("SURFACE_SECONDARY", secondaryStrength, iMarkerAnalyze);
    totSurfaceTransvVelocity2 += secondaryStrength;
    config->SetSurfaceSecondaryStrength(iMarkerAnalyze, secondaryStrength);

    su2double momentumDistortion = surfaceMomentumDistortionTotal[iMarkerAnalyze];
    SetHistoryOutputPerSurfaceValue("SURFACE_MOM_DISTORTION", momentumDistortion, iMarkerAnalyze);
    totMomentumDistortion += momentumDistortion;
    config->SetSurfaceMomentumDistortion(iMarkerAnalyze, momentumDistortion);

    su2double secondOverUniform = secondaryStrength / uniformity;
    SetHistoryOutputPerSurfaceValue("SURFACE_SECOND_OVER_UNIFORM", secondOverUniform, iMarkerAnalyze);
    totSecondOverUniformity += secondOverUniform;
    config->SetSurfaceSecondOverUniform(iMarkerAnalyze, secondOverUniform);

    su2double totalTemperature = surfaceTotalTemperatureTotal[iMarkerAnalyze] * config->GetTemperatureRef();
    SetHistoryOutputPerSurfaceValue("SURFACE_TOTAL_TEMPERATURE", totalTemperature, iMarkerAnalyze);
    totSurfaceTotalTemperature += totalTemperature;
    config->SetSurfaceTotalTemperature(iMarkerAnalyze, totalTemperature);

    su2double totalPressure = surfaceTotalPressureTotal[iMarkerAnalyze] * config->GetPressureRef();
    SetHistoryOutputPerSurfaceValue("SURFACE_TOTAL_PRESSURE", totalPressure, iMarkerAnalyze);
    totSurfaceTotalPressure += totalPressure;
    config->SetSurfaceTotalPressure(iMarkerAnalyze, totalPressure);

    if (species) {
      for (unsigned short iVar = 0; iVar < nSpecies; iVar++) {
        su2double capSpecies = surfaceSpeciesTotal(iMarkerAnalyze, iVar);
        SetHistoryOutputPerSurfaceValue("SURFACE_SPECIES_" + config->GetSpeciesLabel(iVar), capSpecies, iMarkerAnalyze);
        totSurfaceSpecies[iVar] += capSpecies;
        if (iVar == 0) config->SetSurfaceSpecies0(iMarkerAnalyze, capSpecies);
      }
    }
  }

  /*--- Compute the average static pressure drop between two surfaces. Note
   that this assumes we have two surfaces being analyzed and that the outlet
   is first followed by the inlet. This is because we may also want to choose
   outlet values (temperature, uniformity, etc.) for our design problems,
   which require the outlet to be listed first. This is a simple first version
   that could be generalized to a different orders/lists/etc. ---*/

  if (nMarkerAnalyze >= 2) {
    su2double pressureDrop = (surfacePressureTotal[1] - surfacePressureTotal[0]) * config->GetPressureRef();
    for (iMarkerAnalyze = 0; iMarkerAnalyze < nMarkerAnalyze; iMarkerAnalyze++) {
      config->SetSurfacePressureDrop(iMarkerAnalyze, pressureDrop);
    }
    SetHistoryOutputValue("SURFACE_PRESSURE_DROP", pressureDrop);
  }
  SetHistoryOutputValue("SURFACE_MASSFLOW", totSurfaceMassFlow);
  SetHistoryOutputValue("SURFACE_MACH", totSurfaceMach);
  SetHistoryOutputValue("SURFACE_STATIC_TEMPERATURE", totSurfaceTemperature);
  SetHistoryOutputValue("SURFACE_STATIC_PRESSURE", totSurfacePressure);
  SetHistoryOutputValue("AVG_DENSITY", totSurfaceDensity);
  SetHistoryOutputValue("AVG_ENTHALPY", totSurfaceEnthalpy);
  SetHistoryOutputValue("AVG_NORMALVEL", totSurfaceNormalVelocity);
  SetHistoryOutputValue("SURFACE_UNIFORMITY", totSurfaceStreamVelocity2);
  SetHistoryOutputValue("SURFACE_SECONDARY", totSurfaceTransvVelocity2);
  SetHistoryOutputValue("SURFACE_MOM_DISTORTION", totMomentumDistortion);
  SetHistoryOutputValue("SURFACE_SECOND_OVER_UNIFORM", totSecondOverUniformity);
  SetHistoryOutputValue("SURFACE_TOTAL_TEMPERATURE", totSurfaceTotalTemperature);
  SetHistoryOutputValue("SURFACE_TOTAL_PRESSURE", totSurfaceTotalPressure);
  if (species) {
    for (unsigned short iVar = 0; iVar < nSpecies; iVar++) {
      SetHistoryOutputValue("SURFACE_SPECIES_" + config->GetSpeciesLabel(iVar), totSurfaceSpecies[iVar]);
    }

    SetAnalyzeSurfaceSpeciesVariance(solver, geometry, config, surfaceSpeciesTotal, surfaceMassFlowAbsTotal,
                                     surfaceAreaTotal);
  }

  if ((rank == MASTER_NODE) && !config->GetDiscreteAdjoint() && output) {
    cout.precision(6);
    cout.setf(ios::scientific, ios::floatfield);
    cout << endl << "Computing surface mean values." << endl << endl;

    for (iMarkerAnalyze = 0; iMarkerAnalyze < nMarkerAnalyze; iMarkerAnalyze++) {
      cout << "Surface " << config->GetMarkerAnalyzeTagBound(iMarkerAnalyze) << ":" << endl;

      if (nDim == 3) {
        if (siUnits)
          cout << setw(20) << "Area (m^2): ";
        else
          cout << setw(20) << "Area (ft^2): ";
      } else {
        if (siUnits)
          cout << setw(20) << "Area (m): ";
        else
          cout << setw(20) << "Area (ft): ";
      }

      if (siUnits)
        cout << setw(15) << fabs(surfaceAreaTotal[iMarkerAnalyze]);
      else if (usUnits)
        cout << setw(15) << fabs(surfaceAreaTotal[iMarkerAnalyze]) * 12.0 * 12.0;

      cout << endl;

      su2double massFlow = config->GetSurfaceMassFlow(iMarkerAnalyze);
      if (siUnits)
        cout << setw(20) << "Mf (kg/s): " << setw(15) << massFlow;
      else if (usUnits)
        cout << setw(20) << "Mf (lbs/s): " << setw(15) << massFlow;

      su2double normalVelocity = config->GetSurfaceNormalVelocity(iMarkerAnalyze);
      if (siUnits)
        cout << setw(20) << "Vn (m/s): " << setw(15) << normalVelocity;
      else if (usUnits)
        cout << setw(20) << "Vn (ft/s): " << setw(15) << normalVelocity;

      cout << endl;

      su2double uniformity = config->GetSurfaceUniformity(iMarkerAnalyze);
      if (siUnits)
        cout << setw(20) << "Uniformity (m/s): " << setw(15) << uniformity;
      else if (usUnits)
        cout << setw(20) << "Uniformity (ft/s): " << setw(15) << uniformity;

      su2double secondaryStrength = config->GetSurfaceSecondaryStrength(iMarkerAnalyze);
      if (siUnits)
        cout << setw(20) << "Secondary (m/s): " << setw(15) << secondaryStrength;
      else if (usUnits)
        cout << setw(20) << "Secondary (ft/s): " << setw(15) << secondaryStrength;

      cout << endl;

      su2double momentumDistortion = config->GetSurfaceMomentumDistortion(iMarkerAnalyze);
      cout << setw(20) << "Mom. Distortion: " << setw(15) << momentumDistortion;

      su2double secondOverUniform = config->GetSurfaceSecondOverUniform(iMarkerAnalyze);
      cout << setw(20) << "Second/Uniform: " << setw(15) << secondOverUniform;

      cout << endl;

      su2double pressure = config->GetSurfacePressure(iMarkerAnalyze);
      if (siUnits)
        cout << setw(20) << "P (Pa): " << setw(15) << pressure;
      else if (usUnits)
        cout << setw(20) << "P (psf): " << setw(15) << pressure;

      su2double totalPressure = config->GetSurfaceTotalPressure(iMarkerAnalyze);
      if (siUnits)
        cout << setw(20) << "PT (Pa): " << setw(15) << totalPressure;
      else if (usUnits)
        cout << setw(20) << "PT (psf): " << setw(15) << totalPressure;

      cout << endl;

      su2double mach = config->GetSurfaceMach(iMarkerAnalyze);
      cout << setw(20) << "Mach: " << setw(15) << mach;

      su2double density = config->GetSurfaceDensity(iMarkerAnalyze);
      if (siUnits)
        cout << setw(20) << "Rho (kg/m^3): " << setw(15) << density;
      else if (usUnits)
        cout << setw(20) << "Rho (lb/ft^3): " << setw(15) << density * 32.174;

      cout << endl;

      if (compressible || energy) {
        su2double temperature = config->GetSurfaceTemperature(iMarkerAnalyze);
        if (siUnits)
          cout << setw(20) << "T (K): " << setw(15) << temperature;
        else if (usUnits)
          cout << setw(20) << "T (R): " << setw(15) << temperature;

        su2double totalTemperature = config->GetSurfaceTotalTemperature(iMarkerAnalyze);
        if (siUnits)
          cout << setw(20) << "TT (K): " << setw(15) << totalTemperature;
        else if (usUnits)
          cout << setw(20) << "TT (R): " << setw(15) << totalTemperature;

        cout << endl;
      }
    }
    cout.unsetf(ios_base::floatfield);
  }

  std::cout << std::resetiosflags(std::cout.flags());
}

void CFlowOutput::SetAnalyzeSurfaceSpeciesVariance(const CSolver* const* solver, const CGeometry* geometry,
                                                   CConfig* config, const su2activematrix& surfaceSpeciesTotal,
                                                   const vector<su2double>& surfaceMassFlowAbsTotal,
                                                   const vector<su2double>& surfaceAreaTotal) {
  const unsigned short nMarker = config->GetnMarkerAll();
  const unsigned short kindAverage = config->GetKindAverage();

  const bool species = config->GetKindSpeciesModel() == SpeciesModel::SPECIES_TRANSPORT;
  const auto nSpecies = config->GetnSpecies();

  const bool axisymmetric = config->GetAxisymmetric();
  const unsigned short nMarkerAnalyze = config->GetnMarkerAnalyze();

  const auto flowNodes = solver[FLOW_SOL]->GetNodes();
  const CVariable* speciesNodes = species ? solver[SPECIES_SOL]->GetNodes() : nullptr;

  /*--- Compute Variance of species on the analyze markers. This is done after the rest as the average species value is
   * necessary. The variance is computed for all species together and not for each species alone. ---*/
  vector<su2double> surfaceSpeciesVariance(nMarker, 0.0);
  su2double totSurfaceSpeciesVariance = 0.0;

  /*--- sum += (Yj_i - mu_Yj)^2 * weight_i with i representing the node and j the species. ---*/
  for (unsigned short iMarker = 0; iMarker < nMarker; iMarker++) {
    if (config->GetMarkerAllAnalyze(iMarker) == YES) {
      /*--- Find iMarkerAnalyze to iMarker. As SpeciesAvg is accessed via iMarkerAnalyze. ---*/
      unsigned short iMarkerAnalyzeStored = std::numeric_limits<unsigned short>::max();
      for (unsigned short iMarkerAnalyze = 0; iMarkerAnalyze < nMarkerAnalyze; iMarkerAnalyze++)
        if (config->GetMarkerAllTagBound(iMarker) == config->GetMarkerAnalyzeTagBound(iMarkerAnalyze))
          iMarkerAnalyzeStored = iMarkerAnalyze;

      for (unsigned long iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        if (geometry->nodes->GetDomain(iPoint)) {
          const su2double axiFactor = GetAxiFactor(axisymmetric, *geometry->nodes, iPoint, iMarker);

          su2double auxVector[3];
          geometry->vertex[iMarker][iVertex]->GetNormal(auxVector);
          const su2double density = flowNodes->GetDensity(iPoint);
          su2double area = 0.0;
          su2double massFlow = 0.0;

          for (unsigned short iDim = 0; iDim < nDim; iDim++) {
            area += (auxVector[iDim] * axiFactor) * (auxVector[iDim] * axiFactor);
            massFlow += auxVector[iDim] * axiFactor * density * flowNodes->GetVelocity(iPoint, iDim);
          }
          area = sqrt(area);

          su2double weight;
          if (kindAverage == AVERAGE_MASSFLUX)
            weight = abs(massFlow);
          else if (kindAverage == AVERAGE_AREA)
            weight = abs(area);
          else
            weight = 1.0;

          for (unsigned short iVar = 0; iVar < nSpecies; iVar++)
            surfaceSpeciesVariance[iMarker] +=
                pow(speciesNodes->GetSolution(iPoint, iVar) - surfaceSpeciesTotal(iMarkerAnalyzeStored, iVar), 2) *
                weight;
        }
      }
    }
  }

  /*--- MPI Communication ---*/
  vector<su2double> surfaceSpeciesVarianceLocal(nMarkerAnalyze, 0.0);
  vector<su2double> surfaceSpeciesVarianceTotal(nMarkerAnalyze, 0.0);

  for (unsigned short iMarker = 0; iMarker < nMarker; iMarker++) {
    if (config->GetMarkerAllAnalyze(iMarker) == YES) {
      for (unsigned short iMarkerAnalyze = 0; iMarkerAnalyze < nMarkerAnalyze; iMarkerAnalyze++) {
        /*--- Add the Surface_MassFlow, and Surface_Area to the particular boundary ---*/

        if (config->GetMarkerAllTagBound(iMarker) == config->GetMarkerAnalyzeTagBound(iMarkerAnalyze)) {
          surfaceSpeciesVarianceLocal[iMarkerAnalyze] += surfaceSpeciesVariance[iMarker];
        }
      }
    }
  }

  auto allreduce = [](const vector<su2double>& src, vector<su2double>& dst) {
    SU2_MPI::Allreduce(src.data(), dst.data(), src.size(), MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  };
  allreduce(surfaceSpeciesVarianceLocal, surfaceSpeciesVarianceTotal);

  /*--- Divide quantity by weight. ---*/
  for (unsigned short iMarkerAnalyze = 0; iMarkerAnalyze < nMarkerAnalyze; iMarkerAnalyze++) {
    su2double weight;
    if (kindAverage == AVERAGE_MASSFLUX)
      weight = surfaceMassFlowAbsTotal[iMarkerAnalyze];
    else if (kindAverage == AVERAGE_AREA)
      weight = abs(surfaceAreaTotal[iMarkerAnalyze]);
    else
      weight = 1.0;

    if (weight != 0.0) {
      surfaceSpeciesVarianceTotal[iMarkerAnalyze] /= weight;
    } else {
      surfaceSpeciesVariance[iMarkerAnalyze] = 0.0;
    }
  }

  /*--- Set values on markers ---*/
  for (unsigned short iMarkerAnalyze = 0; iMarkerAnalyze < nMarkerAnalyze; iMarkerAnalyze++) {
    su2double speciesVariance = surfaceSpeciesVarianceTotal[iMarkerAnalyze];
    SetHistoryOutputPerSurfaceValue("SURFACE_SPECIES_VARIANCE", speciesVariance, iMarkerAnalyze);
    config->SetSurfaceSpeciesVariance(iMarkerAnalyze, speciesVariance);
    totSurfaceSpeciesVariance += speciesVariance;
  }
  SetHistoryOutputValue("SURFACE_SPECIES_VARIANCE", totSurfaceSpeciesVariance);
}

void CFlowOutput::ConvertVariableSymbolsToIndices(const CPrimitiveIndices<unsigned long>& idx, const bool allowSkip,
                                                  CustomOutput& output) const {
  const auto nameToIndex = PrimitiveNameToIndexMap(idx);

  std::stringstream knownVariables;
  for (const auto& items : nameToIndex) {
    knownVariables << items.first + '\n';
  }
  knownVariables << "TURB[0,1,...]\nRAD[0,1,...]\nSPECIES[0,1,...]\nSCALAR[0,1,...]\n";

  auto indexOfVariable = [](const map<std::string, unsigned long>& nameToIndex, const std::string& var) {
    /*--- Primitives of the flow solver. ---*/
    const auto flowOffset = FLOW_SOL * CustomOutput::MAX_VARS_PER_SOLVER;
    const auto it = nameToIndex.find(var);
    if (it != nameToIndex.end()) return flowOffset + it->second;

    /*--- Index-based (no name) access to variables of other solvers. ---*/
    auto getIndex = [](const std::string& s, int nameLen) {
      /*--- Extract an int from "name[int]", nameLen is the length of "name". ---*/
      return std::stoi(std::string(s.begin() + nameLen + 1, s.end() - 1));
    };

    if (var.rfind("SPECIES", 0) == 0) return SPECIES_SOL * CustomOutput::MAX_VARS_PER_SOLVER + getIndex(var, 7);
    if (var.rfind("SCALAR", 0) == 0) return SPECIES_SOL * CustomOutput::MAX_VARS_PER_SOLVER + getIndex(var, 6);
    if (var.rfind("TURB", 0) == 0) return TURB_SOL * CustomOutput::MAX_VARS_PER_SOLVER + getIndex(var, 4);
    if (var.rfind("RAD", 0) == 0) return RAD_SOL * CustomOutput::MAX_VARS_PER_SOLVER + getIndex(var, 3);
    return CustomOutput::NOT_A_VARIABLE;
  };

  output.otherOutputs.clear();
  output.varIndices.clear();
  output.varIndices.reserve(output.varSymbols.size());

  for (const auto& var : output.varSymbols) {
    output.varIndices.push_back(indexOfVariable(nameToIndex, var));

    if (output.type == OperationType::FUNCTION && output.varIndices.back() != CustomOutput::NOT_A_VARIABLE) {
      SU2_MPI::Error("Custom outputs of type 'Function' cannot reference solver variables.", CURRENT_FUNCTION);
    }
    /*--- Symbol is a valid solver variable. ---*/
    if (output.varIndices.back() < CustomOutput::NOT_A_VARIABLE) continue;

    /*--- An index above NOT_A_VARIABLE is not valid with current solver settings. ---*/
    if (output.varIndices.back() > CustomOutput::NOT_A_VARIABLE) {
      SU2_MPI::Error("Inactive solver variable (" + var + ") used in function " + output.name +
                         "\n"
                         "E.g. this may only be a variable of the compressible solver.",
                     CURRENT_FUNCTION);
    }

    /*--- An index equal to NOT_A_VARIABLE may refer to a history output. ---*/
    output.varIndices.back() += output.otherOutputs.size();
    output.otherOutputs.push_back(GetPtrToHistoryOutput(var));
    if (output.otherOutputs.back() == nullptr) {
      if (!allowSkip) {
        SU2_MPI::Error("Invalid history output or solver variable (" + var + ") used in function " + output.name +
                           "\nValid solvers variables:\n" + knownVariables.str(),
                       CURRENT_FUNCTION);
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

void CFlowOutput::SetCustomOutputs(const CSolver* const* solver, const CGeometry* geometry, const CConfig* config) {
  const bool adjoint = config->GetDiscreteAdjoint();
  const bool axisymmetric = config->GetAxisymmetric();
  const auto* flowNodes = su2staticcast_p<const CFlowVariable*>(solver[FLOW_SOL]->GetNodes());

  /*--- Prepares the functor that maps symbol indices to values at a given point
   * (see ConvertVariableSymbolsToIndices). ---*/
  auto makeFunctor = [&](const auto& output, unsigned long iPoint) {
    return [&, iPoint](unsigned long i) {
      if (i < CustomOutput::NOT_A_VARIABLE) {
        const auto solIdx = i / CustomOutput::MAX_VARS_PER_SOLVER;
        const auto varIdx = i % CustomOutput::MAX_VARS_PER_SOLVER;
        if (solIdx == FLOW_SOL) {
          return flowNodes->GetPrimitive(iPoint, varIdx);
        }
        return solver[solIdx]->GetNodes()->GetSolution(iPoint, varIdx);
      }
      return *output.otherOutputs[i - CustomOutput::NOT_A_VARIABLE];
    };
  };

  /*--- Count probes that need processing and use heuristic to decide ADT vs linear search.
        ADT overhead is only worth it for larger numbers of probes. ---*/
  unsigned long nProbes = 0;
  for (const auto& output : customOutputs) {
    if (!output.skip && output.type == OperationType::PROBE) {
      ++nProbes;
    }
  }

  /*--- Heuristic: Build ADT if we have more than 10 probes. For small numbers of probes,
        the overhead of building the ADT may not be worth it compared to linear search.
        Note: If this threshold is increased, the regression test (probe_performance_11)
        must be updated to ensure the ADT path is still tested. ---*/
  const unsigned long adtThreshold = 10;
  const bool useADT = (nProbes > adtThreshold);

  /*--- Build ADT for probe nearest neighbor search if heuristic suggests it. ---*/
  std::unique_ptr<CADTPointsOnlyClass> probeADT;
  auto buildADT = [&]() {
    const unsigned long nPointDomain = geometry->GetnPointDomain();
    vector<su2double> coords(nDim * nPointDomain);
    vector<unsigned long> pointIDs(nPointDomain);

    for (unsigned long iPoint = 0; iPoint < nPointDomain; ++iPoint) {
      pointIDs[iPoint] = iPoint;
      for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
        coords[iPoint * nDim + iDim] = geometry->nodes->GetCoord(iPoint, iDim);
      }
    }

    /*--- Build global ADT to find nearest nodes across all ranks. ---*/
    probeADT = std::make_unique<CADTPointsOnlyClass>(nDim, nPointDomain, coords.data(), pointIDs.data(), true);
  };

  for (auto& output : customOutputs) {
    if (output.skip) continue;

    if (output.varIndices.empty()) {
      const bool allowSkip = adjoint && (output.type == OperationType::FUNCTION);

      /*--- Setup indices for the symbols in the expression. ---*/
      const auto primIdx = CPrimitiveIndices<unsigned long>(config->GetKindRegime() == EnumRegime::INCOMPRESSIBLE,
                                                            config->GetNEMOProblem(), nDim, config->GetnSpecies());
      ConvertVariableSymbolsToIndices(primIdx, allowSkip, output);
      if (output.skip) continue;

      /*--- Convert marker names to their index (if any) in this rank. Or probe locations to nearest points. ---*/

      if (output.type != OperationType::PROBE) {
        output.markerIndices.clear();
        for (const auto& marker : output.markers) {
          for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); ++iMarker) {
            if (config->GetMarkerAllTagBound(iMarker) == marker) {
              output.markerIndices.push_back(iMarker);
              continue;
            }
          }
        }
      } else {
        if (output.markers.size() != nDim) {
          SU2_MPI::Error("Wrong number of coordinates to specify probe " + output.name, CURRENT_FUNCTION);
        }
        su2double coord[3] = {};
        for (auto iDim = 0u; iDim < nDim; ++iDim) coord[iDim] = std::stod(output.markers[iDim]);
        /*--- Use ADT for efficient nearest neighbor search instead of brute force. ---*/
        su2double minDist = std::numeric_limits<su2double>::max();
        unsigned long minPoint = 0;
        int rankID = -1;
        int rank;
        SU2_MPI::CommRank(SU2_MPI::GetComm(), &rank);

        if (useADT && !probeADT) buildADT();

        if (useADT && probeADT && !probeADT->IsEmpty()) {
          /*--- Use ADT to find the nearest node efficiently (O(log n) instead of O(n)). ---*/
          probeADT->DetermineNearestNode(coord, minDist, minPoint, rankID);
          minDist = pow(minDist, 2);

          /*--- Check if this rank owns the nearest point. ---*/
          output.iPoint = (rankID == rank) ? minPoint : CustomOutput::PROBE_NOT_OWNED;
        } else {
          /*--- Use linear search for small numbers of probes or when ADT is not available. ---*/
          for (auto iPoint = 0ul; iPoint < geometry->GetnPointDomain(); ++iPoint) {
            const su2double dist = GeometryToolbox::SquaredDistance(nDim, coord, geometry->nodes->GetCoord(iPoint));
            if (dist < minDist) {
              minDist = dist;
              minPoint = iPoint;
            }
          }
          /*--- Decide which rank owns the probe using Allreduce. ---*/
          su2double globMinDist;
          SU2_MPI::Allreduce(&minDist, &globMinDist, 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());
          output.iPoint = fabs(minDist - globMinDist) < EPS ? minPoint : CustomOutput::PROBE_NOT_OWNED;
        }
        if (output.iPoint != CustomOutput::PROBE_NOT_OWNED) {
          std::cout << "Probe " << output.name << " is using global point "
                    << geometry->nodes->GetGlobalIndex(output.iPoint) << ", distance from target location is "
                    << sqrt(minDist) << std::endl;
        }
      }
    }

    if (output.type == OperationType::FUNCTION) {
      auto functor = [&](unsigned long i) {
        /*--- Functions only reference other history outputs. ---*/
        return *output.otherOutputs[i - CustomOutput::NOT_A_VARIABLE];
      };
      SetHistoryOutputValue(output.name, output.Eval(functor));
      continue;
    }

    if (output.type == OperationType::PROBE) {
      /*--- Probe evaluation will be done after all outputs are processed, with batched AllReduce. ---*/
      continue;
    }

    /*--- Surface integral of the expression. ---*/

    std::array<su2double, 2> integral = {0.0, 0.0};

    SU2_OMP_PARALLEL {
      std::array<su2double, 2> localIntegral = {0.0, 0.0};

      for (const auto iMarker : output.markerIndices) {
        SU2_OMP_FOR_(schedule(static) SU2_NOWAIT)
        for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; ++iVertex) {
          const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

          if (!geometry->nodes->GetDomain(iPoint)) continue;

          const auto* normal = geometry->vertex[iMarker][iVertex]->GetNormal();

          su2double weight = 1.0;
          if (output.type == OperationType::MASSFLOW_AVG || output.type == OperationType::MASSFLOW_INT) {
            weight = flowNodes->GetDensity(iPoint) * flowNodes->GetProjVel(iPoint, normal);
          } else {
            weight = GeometryToolbox::Norm(nDim, normal);
          }
          weight *= GetAxiFactor(axisymmetric, *geometry->nodes, iPoint, iMarker);
          localIntegral[1] += weight;
          localIntegral[0] += weight * output.Eval(makeFunctor(output, iPoint));
        }
        END_SU2_OMP_FOR
      }
      AtomicAdd(localIntegral[0], integral[0]);
      AtomicAdd(localIntegral[1], integral[1]);
    }
    END_SU2_OMP_PARALLEL

    const auto local = integral;
    SU2_MPI::Allreduce(local.data(), integral.data(), 2, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    if (output.type == OperationType::AREA_AVG || output.type == OperationType::MASSFLOW_AVG) {
      integral[0] /= integral[1];
    }
    SetHistoryOutputValue(output.name, integral[0]);
  }

  /*--- Batch AllReduce for all probe values to reduce MPI communication overhead. ---*/
  if (nProbes > 0) {
    /*--- Evaluate all probe values locally first. ---*/
    vector<su2double> probeValues;
    probeValues.reserve(nProbes);
    for (auto& output : customOutputs) {
      if (output.skip || output.type != OperationType::PROBE) continue;
      su2double value = std::numeric_limits<su2double>::max();
      if (output.iPoint != CustomOutput::PROBE_NOT_OWNED) {
        value = output.Eval(makeFunctor(output, output.iPoint));
      }
      probeValues.push_back(value);
    }

    /*--- Single AllReduce for all probe values. ---*/
    unsigned long nProbesActual = probeValues.size();
    vector<su2double> probeValuesGlobal(nProbesActual);
    SU2_MPI::Allreduce(probeValues.data(), probeValuesGlobal.data(), nProbesActual, MPI_DOUBLE, MPI_MIN,
                       SU2_MPI::GetComm());

    /*--- Set history output values for all probes. ---*/
    unsigned long iProbe = 0;
    for (auto& output : customOutputs) {
      if (output.skip || output.type != OperationType::PROBE) continue;
      SetHistoryOutputValue(output.name, probeValuesGlobal[iProbe++]);
    }
  }
}

// The "AddHistoryOutput(" must not be split over multiple lines to ensure proper python parsing
// clang-format off
void CFlowOutput::AddHistoryOutputFieldsScalarRMSRES(const CConfig* config) {

  switch (TurbModelFamily(config->GetKindTurbModel())) {
    case TurbFamily::SA:
      /// DESCRIPTION: Root-mean square residual of nu tilde (SA model).
      AddHistoryOutput("RMS_NU_TILDE", "rms[nu]", ScreenOutputFormat::FIXED, "RMS_RES", "Root-mean square residual of nu tilde (SA model).", HistoryFieldType::RESIDUAL);
      if (config->GetSBSParam().stochasticBackscatter && config->GetSBSParam().sbsCtau > 0.0) {
        /// DESCRIPTION: Root-mean square residual of stochastic vector x-component (Stochastic Backscatter Model).
        AddHistoryOutput("RMS_STOCH_VAR-X", "rms[stoch_x]", ScreenOutputFormat::FIXED, "RMS_RES", "Root-mean square residual of stochastic vector x-component (Stochastic Backscatter Model).", HistoryFieldType::RESIDUAL);
        /// DESCRIPTION: Root-mean square residual of stochastic vector y-component (Stochastic Backscatter Model).
        AddHistoryOutput("RMS_STOCH_VAR-Y", "rms[stoch_y]", ScreenOutputFormat::FIXED, "RMS_RES", "Root-mean square residual of stochastic vector y-component (Stochastic Backscatter Model).", HistoryFieldType::RESIDUAL);
        /// DESCRIPTION: Root-mean square residual of stochastic vector z-component (Stochastic Backscatter Model).
        AddHistoryOutput("RMS_STOCH_VAR-Z", "rms[stoch_z]", ScreenOutputFormat::FIXED, "RMS_RES", "Root-mean square residual of stochastic vector z-component (Stochastic Backscatter Model).", HistoryFieldType::RESIDUAL);
      }
      break;

    case TurbFamily::KW:
      /// DESCRIPTION: Root-mean square residual of kinetic energy (SST model).
      AddHistoryOutput("RMS_TKE", "rms[k]",  ScreenOutputFormat::FIXED, "RMS_RES", "Root-mean square residual of kinetic energy (SST model).", HistoryFieldType::RESIDUAL);
      /// DESCRIPTION: Root-mean square residual of the dissipation (SST model).
      AddHistoryOutput("RMS_DISSIPATION", "rms[w]",  ScreenOutputFormat::FIXED, "RMS_RES", "Root-mean square residual of dissipation (SST model).", HistoryFieldType::RESIDUAL);
      break;

    case TurbFamily::NONE: break;
  }
  switch (config->GetKindTransModel()) {

    case TurbTransModel::LM:
      /// DESCRIPTION: Root-mean square residual of the intermittency (LM model).
      AddHistoryOutput("RMS_INTERMITTENCY", "rms[LM_1]",  ScreenOutputFormat::FIXED, "RMS_RES", "Root-mean square residual of intermittency (LM model).", HistoryFieldType::RESIDUAL);
      /// DESCRIPTION: Root-mean square residual of the momentum thickness Reynolds number (LM model).
      AddHistoryOutput("RMS_RE_THETA_T", "rms[LM_2]",  ScreenOutputFormat::FIXED, "RMS_RES", "Root-mean square residual of momentum thickness Reynolds number (LM model).", HistoryFieldType::RESIDUAL);
      break;

    case TurbTransModel::NONE: break;
  }

  switch (config->GetKindSpeciesModel()) {
    case SpeciesModel::SPECIES_TRANSPORT: {
      for (unsigned short iVar = 0; iVar < config->GetnSpecies(); iVar++) {
        AddHistoryOutput("RMS_SPECIES_" + config->GetSpeciesLabel(iVar), "rms[rho*Y_" + config->GetSpeciesLabel(iVar)+"]", ScreenOutputFormat::FIXED, "RMS_RES", "Root-mean square residual of transported species.", HistoryFieldType::RESIDUAL);
      }
      break;
    }
    case SpeciesModel::FLAMELET: {
      const auto& flameletConfigOptions = config->GetFlameletParsedOptions();
      /*--- Controlling variable transport. ---*/
      for (auto iCV = 0u; iCV < flameletConfigOptions.nControlVars; iCV++){
        const auto& cvName = flameletConfigOptions.controllingVariableNames[iCV];
        AddHistoryOutput("RMS_"+cvName, "rms["+cvName+"]",ScreenOutputFormat::FIXED, "RMS_RES", "Root-mean squared residual of " + cvName + " controlling variable equation.", HistoryFieldType::RESIDUAL);
      }
      if (flameletConfigOptions.thickenedflameCorrection)
        AddHistoryOutput("THICKNESS","flamethickness",ScreenOutputFormat::FIXED, "FLAME_THICKNESS", "Flame thickness used for thickened flame correction model.", HistoryFieldType::COEFFICIENT);

      /*--- auxiliary species transport ---*/
      for (auto iScalar = 0u; iScalar < flameletConfigOptions.nUserScalars; iScalar++){
        const auto& scalarName = flameletConfigOptions.userScalarNames[iScalar];
        AddHistoryOutput("RMS_"+scalarName, "rms["+scalarName+"]", ScreenOutputFormat::FIXED  , "RMS_RES", "Root-mean squared residual of the "+scalarName+" mass fraction equation." , HistoryFieldType::RESIDUAL);
      }
      break;
    }
    case SpeciesModel::NONE: break;
  }
}

void CFlowOutput::AddHistoryOutputFieldsScalarMAXRES(const CConfig* config) {

  switch (TurbModelFamily(config->GetKindTurbModel())) {
    case TurbFamily::SA:
      /// DESCRIPTION: Maximum residual of nu tilde (SA model).
      AddHistoryOutput("MAX_NU_TILDE", "max[nu]", ScreenOutputFormat::FIXED, "MAX_RES", "Maximum residual of nu tilde (SA model).", HistoryFieldType::RESIDUAL);
      if (config->GetSBSParam().stochasticBackscatter && config->GetSBSParam().sbsCtau > 0.0) {
        /// DESCRIPTION: Maximum residual of stochastic vector x-component (Stochastic Backscatter Model).
        AddHistoryOutput("MAX_STOCH_VAR-X", "max[stoch_x]", ScreenOutputFormat::FIXED, "MAX_RES", "Maximum residual of stochastic vector x-component (Stochastic Backscatter Model).", HistoryFieldType::RESIDUAL);
        /// DESCRIPTION: Maximum residual of stochastic vector y-component (Stochastic Backscatter Model).
        AddHistoryOutput("MAX_STOCH_VAR-Y", "max[stoch_y]", ScreenOutputFormat::FIXED, "MAX_RES", "Maximum residual of stochastic vector y-component (Stochastic Backscatter Model).", HistoryFieldType::RESIDUAL);
        /// DESCRIPTION: Maximum residual of stochastic vector z-component (Stochastic Backscatter Model).
        AddHistoryOutput("MAX_STOCH_VAR-Z", "max[stoch_z]", ScreenOutputFormat::FIXED, "MAX_RES", "Maximum residual of stochastic vector z-component (Stochastic Backscatter Model).", HistoryFieldType::RESIDUAL);
      }
      break;

    case TurbFamily::KW:
      /// DESCRIPTION: Maximum residual of kinetic energy (SST model).
      AddHistoryOutput("MAX_TKE", "max[k]",  ScreenOutputFormat::FIXED, "MAX_RES", "Maximum residual of kinetic energy (SST model).", HistoryFieldType::RESIDUAL);
      /// DESCRIPTION: Maximum residual of the dissipation (SST model).
      AddHistoryOutput("MAX_DISSIPATION", "max[w]",  ScreenOutputFormat::FIXED, "MAX_RES", "Maximum residual of dissipation (SST model).", HistoryFieldType::RESIDUAL);
      break;

    case TurbFamily::NONE:
      break;
  }

  switch (config->GetKindTransModel()) {

    case TurbTransModel::LM:
      /// DESCRIPTION: Maximum residual of the intermittency (LM model).
      AddHistoryOutput("MAX_INTERMITTENCY", "max[LM_1]",  ScreenOutputFormat::FIXED, "MAX_RES", "Maximum residual of the intermittency (LM model).", HistoryFieldType::RESIDUAL);
      /// DESCRIPTION: Maximum residual of the momentum thickness Reynolds number (LM model).
      AddHistoryOutput("MAX_RE_THETA_T", "max[LM_2]",  ScreenOutputFormat::FIXED, "MAX_RES", "Maximum residual of the momentum thickness Reynolds number (LM model).", HistoryFieldType::RESIDUAL);
      break;

    case TurbTransModel::NONE:
      break;
  }

  switch (config->GetKindSpeciesModel()) {
    case SpeciesModel::SPECIES_TRANSPORT: {
      for (unsigned short iVar = 0; iVar < config->GetnSpecies(); iVar++) {
        AddHistoryOutput("MAX_SPECIES_" + config->GetSpeciesLabel(iVar), "max[rho*Y_" + config->GetSpeciesLabel(iVar)+"]", ScreenOutputFormat::FIXED, "MAX_RES", "Maximum residual of transported species.", HistoryFieldType::RESIDUAL);
      }
      break;
    }
    case SpeciesModel::FLAMELET: {
      const auto& flameletConfigOptions = config->GetFlameletParsedOptions();
      /*--- Controlling variable transport. ---*/
      for (auto iCV=0u; iCV < flameletConfigOptions.nControlVars; iCV++){
        const auto& cvName = flameletConfigOptions.controllingVariableNames[iCV];
        AddHistoryOutput("MAX_" + cvName, "max[" + cvName + "]", ScreenOutputFormat::FIXED, "MAX_RES", "Maximum residual of the " + cvName + " equation.", HistoryFieldType::RESIDUAL);
      }

      /*--- auxiliary species transport ---*/
      for (auto iScalar = 0u; iScalar < flameletConfigOptions.nUserScalars; iScalar++){
        const auto& scalarName = flameletConfigOptions.userScalarNames[iScalar];
        AddHistoryOutput("MAX_" + scalarName, "max[" + scalarName + "]", ScreenOutputFormat::FIXED  , "MAX_RES", "Maximum residual of the " + scalarName + " mass fraction equation." , HistoryFieldType::RESIDUAL);
      }
      break;
    }
    case SpeciesModel::NONE: break;
  }
}

void CFlowOutput::AddHistoryOutputFieldsScalarBGSRES(const CConfig* config) {
  if (!multiZone) return;

  switch (TurbModelFamily(config->GetKindTurbModel())) {
    case TurbFamily::SA:
      /// DESCRIPTION: Maximum residual of nu tilde (SA model).
      AddHistoryOutput("BGS_NU_TILDE", "bgs[nu]", ScreenOutputFormat::FIXED, "BGS_RES", "BGS residual of nu tilde (SA model).", HistoryFieldType::RESIDUAL);
      if (config->GetSBSParam().stochasticBackscatter && config->GetSBSParam().sbsCtau > 0.0) {
        /// DESCRIPTION: Maximum residual of stochastic vector x-component (Stochastic Backscatter Model).
        AddHistoryOutput("BGS_STOCH_VAR-X", "bgs[stoch_x]", ScreenOutputFormat::FIXED, "BGS_RES", "BGS residual of stochastic vector x-component (Stochastic Backscatter Model).", HistoryFieldType::RESIDUAL);
        /// DESCRIPTION: Maximum residual of stochastic vector y-component (Stochastic Backscatter Model).
        AddHistoryOutput("BGS_STOCH_VAR-Y", "bgs[stoch_y]", ScreenOutputFormat::FIXED, "BGS_RES", "BGS residual of stochastic vector y-component (Stochastic Backscatter Model).", HistoryFieldType::RESIDUAL);
        /// DESCRIPTION: Maximum residual of stochastic vector z-component (Stochastic Backscatter Model).
        AddHistoryOutput("BGS_STOCH_VAR-Z", "bgs[stoch_z]", ScreenOutputFormat::FIXED, "BGS_RES", "BGS residual of stochastic vector z-component (Stochastic Backscatter Model).", HistoryFieldType::RESIDUAL);
      }
      break;

    case TurbFamily::KW:
      /// DESCRIPTION: Maximum residual of kinetic energy (SST model).
      AddHistoryOutput("BGS_TKE", "bgs[k]", ScreenOutputFormat::FIXED, "BGS_RES", "BGS residual of kinetic energy (SST model).", HistoryFieldType::RESIDUAL);
      /// DESCRIPTION: Maximum residual of the dissipation (SST model).
      AddHistoryOutput("BGS_DISSIPATION", "bgs[w]",  ScreenOutputFormat::FIXED, "BGS_RES", "BGS residual of dissipation (SST model).", HistoryFieldType::RESIDUAL);
      break;

    case TurbFamily::NONE: break;
  }

  switch (config->GetKindTransModel()) {
    case TurbTransModel::LM:
      /// DESCRIPTION: Maximum residual of the intermittency (LM model).
      AddHistoryOutput("BGS_INTERMITTENCY", "bgs[LM_1]", ScreenOutputFormat::FIXED, "BGS_RES", "BGS residual of the intermittency (LM model).", HistoryFieldType::RESIDUAL);
      /// DESCRIPTION: Maximum residual of the momentum thickness Reynolds number (LM model).
      AddHistoryOutput("BGS_RE_THETA_T", "bgs[LM_2]",  ScreenOutputFormat::FIXED, "BGS_RES", "BGS residual of the momentum thickness Reynolds number (LM model).", HistoryFieldType::RESIDUAL);
      break;

    case TurbTransModel::NONE: break;
  }

  switch (config->GetKindSpeciesModel()) {
    case SpeciesModel::SPECIES_TRANSPORT: {
      for (unsigned short iVar = 0; iVar < config->GetnSpecies(); iVar++) {
        AddHistoryOutput("BGS_SPECIES_" + config->GetSpeciesLabel(iVar), "bgs[rho*Y_" + config->GetSpeciesLabel(iVar)+"]", ScreenOutputFormat::FIXED, "BGS_RES", "Maximum residual of transported species.", HistoryFieldType::RESIDUAL);
      }
      break;
    }
    case SpeciesModel::FLAMELET: {
      const auto& flameletConfigOptions = config->GetFlameletParsedOptions();
      /*--- Controlling variable transport. ---*/
      for (auto iCV=0u; iCV < flameletConfigOptions.nControlVars; iCV++){
        const auto& cvName = flameletConfigOptions.controllingVariableNames[iCV];
        AddHistoryOutput("BGS_" + cvName, "bgs[" + cvName + "]", ScreenOutputFormat::FIXED, "BGS_RES", "BGS residual of the " + cvName + " controlling variable equation.", HistoryFieldType::RESIDUAL);
      }

      /*--- auxiliary species transport ---*/
      for (auto iScalar = 0u; iScalar < flameletConfigOptions.nUserScalars; iScalar++){
        const auto& scalarName = flameletConfigOptions.userScalarNames[iScalar];
        AddHistoryOutput("BGS_"+scalarName, "bgs["+scalarName+"]", ScreenOutputFormat::FIXED  , "BGS_RES", "BGS residual of the "+scalarName+" mass fraction equation." , HistoryFieldType::RESIDUAL);
      }
      break;
    }
    case SpeciesModel::NONE: break;
  }
}

void CFlowOutput::AddHistoryOutputFieldsScalarLinsol(const CConfig* config) {
  if (config->GetKindTurbModel() != TurbModel::NONE) {
    AddHistoryOutput("LINSOL_ITER_TURB", "LinSolIterTurb", ScreenOutputFormat::INTEGER, "LINSOL", "Number of iterations of the linear solver for turbulence solver.");
    AddHistoryOutput("LINSOL_RESIDUAL_TURB", "LinSolResTurb", ScreenOutputFormat::FIXED, "LINSOL", "Residual of the linear solver for turbulence solver.");
  }

  if (config->GetKindTransModel() != TurbTransModel::NONE) {
    AddHistoryOutput("LINSOL_ITER_TRANS", "LinSolIterTrans", ScreenOutputFormat::INTEGER, "LINSOL", "Number of iterations of the linear solver for transition solver.");
    AddHistoryOutput("LINSOL_RESIDUAL_TRANS", "LinSolResTrans", ScreenOutputFormat::FIXED, "LINSOL", "Residual of the linear solver for transition solver.");
  }

  switch (config->GetKindSpeciesModel()) {
    case SpeciesModel::SPECIES_TRANSPORT: {
      AddHistoryOutput("LINSOL_ITER_SPECIES", "LinSolIterSpecies", ScreenOutputFormat::INTEGER, "LINSOL", "Number of iterations of the linear solver for species solver.");
      AddHistoryOutput("LINSOL_RESIDUAL_SPECIES", "LinSolResSpecies", ScreenOutputFormat::FIXED, "LINSOL", "Residual of the linear solver for species solver.");
      break;
    }
    case SpeciesModel::FLAMELET: {
      AddHistoryOutput("LINSOL_ITER_FLAMELET", "LinSolIterSpecies", ScreenOutputFormat::INTEGER, "LINSOL", "Number of iterations of the linear solver for flamelet solver.");
      AddHistoryOutput("LINSOL_RESIDUAL_FLAMELET", "LinSolResSpecies", ScreenOutputFormat::FIXED, "LINSOL", "Residual of the linear solver for flamelet solver.");
      break;
    }
    case SpeciesModel::NONE: break;
  }
}
// clang-format on

void CFlowOutput::LoadHistoryDataScalar(const CConfig* config, const CSolver* const* solver) {
  switch (TurbModelFamily(config->GetKindTurbModel())) {
    case TurbFamily::SA:
      SetHistoryOutputValue("RMS_NU_TILDE", log10(solver[TURB_SOL]->GetResRMS(0)));
      SetHistoryOutputValue("MAX_NU_TILDE", log10(solver[TURB_SOL]->GetResMax(0)));
      if (config->GetSBSParam().stochasticBackscatter && config->GetSBSParam().sbsCtau > 0.0) {
        SetHistoryOutputValue("RMS_STOCH_VAR-X", log10(solver[TURB_SOL]->GetResRMS(1)));
        SetHistoryOutputValue("RMS_STOCH_VAR-Y", log10(solver[TURB_SOL]->GetResRMS(2)));
        SetHistoryOutputValue("RMS_STOCH_VAR-Z", log10(solver[TURB_SOL]->GetResRMS(3)));
        SetHistoryOutputValue("MAX_STOCH_VAR-X", log10(solver[TURB_SOL]->GetResMax(1)));
        SetHistoryOutputValue("MAX_STOCH_VAR-Y", log10(solver[TURB_SOL]->GetResMax(2)));
        SetHistoryOutputValue("MAX_STOCH_VAR-Z", log10(solver[TURB_SOL]->GetResMax(3)));
      }
      if (multiZone) {
        SetHistoryOutputValue("BGS_NU_TILDE", log10(solver[TURB_SOL]->GetResBGS(0)));
        if (config->GetSBSParam().stochasticBackscatter && config->GetSBSParam().sbsCtau > 0.0) {
          SetHistoryOutputValue("BGS_STOCH_VAR-X", log10(solver[TURB_SOL]->GetResBGS(1)));
          SetHistoryOutputValue("BGS_STOCH_VAR-Y", log10(solver[TURB_SOL]->GetResBGS(2)));
          SetHistoryOutputValue("BGS_STOCH_VAR-Z", log10(solver[TURB_SOL]->GetResBGS(3)));
        }
      }
      break;

    case TurbFamily::KW:
      SetHistoryOutputValue("RMS_TKE", log10(solver[TURB_SOL]->GetResRMS(0)));
      SetHistoryOutputValue("RMS_DISSIPATION", log10(solver[TURB_SOL]->GetResRMS(1)));
      SetHistoryOutputValue("MAX_TKE", log10(solver[TURB_SOL]->GetResMax(0)));
      SetHistoryOutputValue("MAX_DISSIPATION", log10(solver[TURB_SOL]->GetResMax(1)));
      if (multiZone) {
        SetHistoryOutputValue("BGS_TKE", log10(solver[TURB_SOL]->GetResBGS(0)));
        SetHistoryOutputValue("BGS_DISSIPATION", log10(solver[TURB_SOL]->GetResBGS(1)));
      }
      break;

    case TurbFamily::NONE:
      break;
  }

  if (config->GetKindTurbModel() != TurbModel::NONE) {
    SetHistoryOutputValue("LINSOL_ITER_TURB", solver[TURB_SOL]->GetIterLinSolver());
    SetHistoryOutputValue("LINSOL_RESIDUAL_TURB", log10(solver[TURB_SOL]->GetResLinSolver()));
  }

  switch (config->GetKindTransModel()) {
    case TurbTransModel::LM:
      SetHistoryOutputValue("RMS_INTERMITTENCY", log10(solver[TRANS_SOL]->GetResRMS(0)));
      SetHistoryOutputValue("RMS_RE_THETA_T", log10(solver[TRANS_SOL]->GetResRMS(1)));
      SetHistoryOutputValue("MAX_INTERMITTENCY", log10(solver[TRANS_SOL]->GetResMax(0)));
      SetHistoryOutputValue("MAX_RE_THETA_T", log10(solver[TRANS_SOL]->GetResMax(1)));
      if (multiZone) {
        SetHistoryOutputValue("BGS_INTERMITTENCY", log10(solver[TRANS_SOL]->GetResBGS(0)));
        SetHistoryOutputValue("BGS_RE_THETA_T", log10(solver[TRANS_SOL]->GetResBGS(1)));
      }
      SetHistoryOutputValue("LINSOL_ITER_TRANS", solver[TRANS_SOL]->GetIterLinSolver());
      SetHistoryOutputValue("LINSOL_RESIDUAL_TRANS", log10(solver[TRANS_SOL]->GetResLinSolver()));
      break;

    case TurbTransModel::NONE:
      break;
  }

  switch (config->GetKindSpeciesModel()) {
    case SpeciesModel::SPECIES_TRANSPORT: {
      for (unsigned short iVar = 0; iVar < config->GetnSpecies(); iVar++) {
        SetHistoryOutputValue("RMS_SPECIES_" + config->GetSpeciesLabel(iVar),
                              log10(solver[SPECIES_SOL]->GetResRMS(iVar)));
        SetHistoryOutputValue("MAX_SPECIES_" + config->GetSpeciesLabel(iVar),
                              log10(solver[SPECIES_SOL]->GetResMax(iVar)));
        if (multiZone) {
          SetHistoryOutputValue("BGS_SPECIES_" + config->GetSpeciesLabel(iVar),
                                log10(solver[SPECIES_SOL]->GetResBGS(iVar)));
        }
      }
      SetHistoryOutputValue("LINSOL_ITER_SPECIES", solver[SPECIES_SOL]->GetIterLinSolver());
      SetHistoryOutputValue("LINSOL_RESIDUAL_SPECIES", log10(solver[SPECIES_SOL]->GetResLinSolver()));
      break;
    }

    case SpeciesModel::FLAMELET: {
      const auto& flameletConfigOptions = config->GetFlameletParsedOptions();
      /*--- Controlling variable transport. ---*/
      for (auto iCV = 0u; iCV < flameletConfigOptions.nControlVars; iCV++) {
        const auto& cvName = flameletConfigOptions.controllingVariableNames[iCV];
        SetHistoryOutputValue("RMS_" + cvName, log10(solver[SPECIES_SOL]->GetResRMS(iCV)));
        SetHistoryOutputValue("MAX_" + cvName, log10(solver[SPECIES_SOL]->GetResMax(iCV)));
        if (multiZone) {
          SetHistoryOutputValue("BGS_" + cvName, log10(solver[SPECIES_SOL]->GetResBGS(iCV)));
        }
      }
      /*--- auxiliary species transport ---*/
      for (unsigned short iReactant = 0; iReactant < flameletConfigOptions.nUserScalars; iReactant++) {
        const auto& speciesName = flameletConfigOptions.userScalarNames[iReactant];
        SetHistoryOutputValue("RMS_" + speciesName,
                              log10(solver[SPECIES_SOL]->GetResRMS(flameletConfigOptions.nControlVars + iReactant)));
        SetHistoryOutputValue("MAX_" + speciesName,
                              log10(solver[SPECIES_SOL]->GetResMax(flameletConfigOptions.nControlVars + iReactant)));
        if (multiZone) {
          SetHistoryOutputValue("BGS_" + speciesName,
                                log10(solver[SPECIES_SOL]->GetResBGS(flameletConfigOptions.nControlVars + iReactant)));
        }
      }

      if (flameletConfigOptions.thickenedflameCorrection)
        SetHistoryOutputValue("THICKNESS", solver[SPECIES_SOL]->GetFlameThickness());

      SetHistoryOutputValue("LINSOL_ITER_FLAMELET", solver[SPECIES_SOL]->GetIterLinSolver());
      SetHistoryOutputValue("LINSOL_RESIDUAL_FLAMELET", log10(solver[SPECIES_SOL]->GetResLinSolver()));
    } break;

    case SpeciesModel::NONE:
      break;
  }
}

void CFlowOutput::SetVolumeOutputFieldsScalarSolution(const CConfig* config) {
  /*--- Only place outputs of the "SOLUTION" group here. ---*/

  switch (TurbModelFamily(config->GetKindTurbModel())) {
    case TurbFamily::SA:
      AddVolumeOutput("NU_TILDE", "Nu_Tilde", "SOLUTION", "Spalart-Allmaras variable");
      if (config->GetSBSParam().stochasticBackscatter && config->GetSBSParam().sbsCtau > 0.0) {
        AddVolumeOutput("STOCHVAR_X", "StochVar_x", "SOLUTION", "x-component of the stochastic vector potential");
        AddVolumeOutput("STOCHVAR_Y", "StochVar_y", "SOLUTION", "y-component of the stochastic vector potential");
        AddVolumeOutput("STOCHVAR_Z", "StochVar_z", "SOLUTION", "z-component of the stochastic vector potential");
      }
      break;

    case TurbFamily::KW:
      AddVolumeOutput("TKE", "Turb_Kin_Energy", "SOLUTION", "Turbulent kinetic energy");
      AddVolumeOutput("DISSIPATION", "Omega", "SOLUTION", "Rate of dissipation");
      break;

    case TurbFamily::NONE:
      break;
  }

  switch (config->GetKindTransModel()) {
    case TurbTransModel::LM:
      AddVolumeOutput("INTERMITTENCY", "LM_gamma", "SOLUTION", "LM intermittency");
      AddVolumeOutput("RE_THETA_T", "LM_Re_t", "SOLUTION", "LM RE_THETA_T");
      break;

    case TurbTransModel::NONE:
      break;
  }

  switch (config->GetKindSpeciesModel()) {
    case SpeciesModel::SPECIES_TRANSPORT:
      for (unsigned short iVar = 0; iVar < config->GetnSpecies(); iVar++) {
        AddVolumeOutput("SPECIES_" + config->GetSpeciesLabel(iVar), "Species_" + config->GetSpeciesLabel(iVar),
                        "SOLUTION", "Species_" + config->GetSpeciesLabel(iVar) + " mass fraction");
      }
      break;
    case SpeciesModel::FLAMELET: {
      const auto& flameletConfigOptions = config->GetFlameletParsedOptions();
      /*--- Controlling variables. ---*/
      for (auto iCV = 0u; iCV < flameletConfigOptions.nControlVars; iCV++) {
        const auto& cvName = flameletConfigOptions.controllingVariableNames[iCV];
        AddVolumeOutput(cvName, cvName, "SOLUTION", cvName + " solution.");
      }
      /*--- auxiliary species ---*/
      for (auto iReactant = 0u; iReactant < flameletConfigOptions.nUserScalars; iReactant++) {
        const auto& speciesName = flameletConfigOptions.userScalarNames[iReactant];
        AddVolumeOutput(speciesName, speciesName, "SOLUTION", speciesName + "Mass fraction solution");
      }
    } break;
    case SpeciesModel::NONE:
      break;
  }
}

void CFlowOutput::LoadCustomAndComboObjectiveFunctions(CConfig* config, CGeometry* geometry, CSolver** solver) {
  LoadHistoryData(config, geometry, solver);
}

void CFlowOutput::SetVolumeOutputFieldsScalarResidual(const CConfig* config) {
  /*--- Only place outputs of the "RESIDUAL" group here. ---*/

  switch (TurbModelFamily(config->GetKindTurbModel())) {
    case TurbFamily::SA:
      AddVolumeOutput("RES_NU_TILDE", "Residual_Nu_Tilde", "RESIDUAL", "Residual of the Spalart-Allmaras variable");
      if (config->GetSBSParam().stochasticBackscatter && config->GetSBSParam().sbsCtau > 0.0) {
        AddVolumeOutput("RES_STOCHVAR_X", "Residual_StochVar_X", "RESIDUAL",
                        "Residual of the x-component of the stochastic vector potential");
        AddVolumeOutput("RES_STOCHVAR_Y", "Residual_StochVar_Y", "RESIDUAL",
                        "Residual of the y-component of the stochastic vector potential");
        AddVolumeOutput("RES_STOCHVAR_Z", "Residual_StochVar_Z", "RESIDUAL",
                        "Residual of the z-component of the stochastic vector potential");
      }
      break;

    case TurbFamily::KW:
      AddVolumeOutput("RES_TKE", "Residual_TKE", "RESIDUAL", "Residual of turbulent kinetic energy");
      AddVolumeOutput("RES_DISSIPATION", "Residual_Omega", "RESIDUAL", "Residual of the rate of dissipation");
      break;

    case TurbFamily::NONE:
      break;
  }

  switch (config->GetKindSpeciesModel()) {
    case SpeciesModel::SPECIES_TRANSPORT:
      for (unsigned short iVar = 0; iVar < config->GetnSpecies(); iVar++) {
        AddVolumeOutput("RES_SPECIES_" + config->GetSpeciesLabel(iVar),
                        "Residual_Species_" + config->GetSpeciesLabel(iVar), "RESIDUAL",
                        "Residual of the transported species " + config->GetSpeciesLabel(iVar));
      }
      break;
    case SpeciesModel::FLAMELET: {
      const auto& flameletConfigOptions = config->GetFlameletParsedOptions();
      /*--- Residuals for controlling variable transport equations. ---*/
      for (auto iCV = 0u; iCV < flameletConfigOptions.nControlVars; iCV++) {
        const auto& cvName = flameletConfigOptions.controllingVariableNames[iCV];
        AddVolumeOutput("RES_" + cvName, "Residual_" + cvName, "RESIDUAL",
                        "Residual of " + cvName + " controlling variable.");
      }
      /*--- residuals for auxiliary species transport equations ---*/
      for (unsigned short iReactant = 0; iReactant < flameletConfigOptions.nUserScalars; iReactant++) {
        const auto& speciesName = flameletConfigOptions.userScalarNames[iReactant];
        AddVolumeOutput("RES_" + speciesName, "Residual_" + speciesName, "RESIDUAL",
                        "Residual of the " + speciesName + " equation");
      }
    } break;
    case SpeciesModel::NONE:
      break;
  }

  switch (config->GetKindTransModel()) {
    case TurbTransModel::LM:
      AddVolumeOutput("RES_INTERMITTENCY", "Residual_LM_intermittency", "RESIDUAL", "Residual of LM intermittency");
      AddVolumeOutput("RES_RE_THETA_T", "Residual_LM_RE_THETA_T", "RESIDUAL", "Residual of LM RE_THETA_T");
      break;

    case TurbTransModel::NONE:
      break;
  }
}

void CFlowOutput::SetVolumeOutputFieldsScalarLimiter(const CConfig* config) {
  /*--- Only place outputs of the "SOLUTION" group for species transport here. ---*/

  if (config->GetKindSlopeLimitTurb() != LIMITER::NONE) {
    switch (TurbModelFamily(config->GetKindTurbModel())) {
      case TurbFamily::SA:
        AddVolumeOutput("LIMITER_NU_TILDE", "Limiter_Nu_Tilde", "LIMITER",
                        "Limiter value of the Spalart-Allmaras variable");
        break;

      case TurbFamily::KW:
        AddVolumeOutput("LIMITER_TKE", "Limiter_TKE", "LIMITER", "Limiter value of turb. kinetic energy");
        AddVolumeOutput("LIMITER_DISSIPATION", "Limiter_Omega", "LIMITER", "Limiter value of dissipation rate");
        break;

      case TurbFamily::NONE:
        break;
    }
  }

  if (config->GetKindSlopeLimitSpecies() != LIMITER::NONE) {
    switch (config->GetKindSpeciesModel()) {
      case SpeciesModel::SPECIES_TRANSPORT:
        for (unsigned short iVar = 0; iVar < config->GetnSpecies(); iVar++)
          AddVolumeOutput("LIMITER_SPECIES_" + config->GetSpeciesLabel(iVar),
                          "Limiter_Species_" + config->GetSpeciesLabel(iVar), "LIMITER",
                          "Limiter value of the transported species " + config->GetSpeciesLabel(iVar));
        break;
      case SpeciesModel::FLAMELET: {
        const auto& flameletConfigOptions = config->GetFlameletParsedOptions();
        /*--- Limiter for controlling variables transport. ---*/
        for (auto iCV = 0u; iCV < flameletConfigOptions.nControlVars; iCV++) {
          const auto& cvName = flameletConfigOptions.controllingVariableNames[iCV];
          AddVolumeOutput("LIMITER_" + cvName, "Limiter_" + cvName, "LIMITER",
                          "Limiter of " + cvName + " controlling variable.");
        }
        /*--- limiter for auxiliary species transport ---*/
        for (unsigned short iReactant = 0; iReactant < flameletConfigOptions.nUserScalars; iReactant++) {
          const auto& speciesName = flameletConfigOptions.userScalarNames[iReactant];
          AddVolumeOutput("LIMITER_" + speciesName, "LIMITER_" + speciesName, "LIMITER",
                          "Limiter value for the " + speciesName + " equation");
        }
      } break;
      default:
        break;
    }
  }
}

void CFlowOutput::SetVolumeOutputFieldsScalarPrimitive(const CConfig* config) {
  /*--- Only place outputs of the "PRIMITIVE" group for scalar transport here. ---*/

  switch (config->GetKindSpeciesModel()) {
    case SpeciesModel::SPECIES_TRANSPORT:
      for (unsigned short iVar = 0; iVar < config->GetnSpecies(); iVar++) {
        AddVolumeOutput("DIFFUSIVITY_" + config->GetSpeciesLabel(iVar), "Diffusivity_" + config->GetSpeciesLabel(iVar),
                        "PRIMITIVE", "Diffusivity of the transported species " + config->GetSpeciesLabel(iVar));
        if (config->GetCanteraCombustion()) {
          AddVolumeOutput("CHEMICAL_SOURCE_TERM_" + config->GetSpeciesLabel(iVar),
                          "Chemical_Source_Term_" + config->GetSpeciesLabel(iVar), "PRIMITIVE",
                          "Chemical source term of the transported species " + config->GetSpeciesLabel(iVar));
        }
      }
      if (config->GetCanteraCombustion())
        AddVolumeOutput("HEAT_RELEASE", "Heat_Release", "PRIMITIVE", "Heat release due to combustion");
      break;
    default:
      break;
  }

  switch (config->GetKindTransModel()) {
    case TurbTransModel::LM:
      AddVolumeOutput("INTERMITTENCY_SEP", "LM_gamma_sep", "PRIMITIVE", "LM intermittency");
      AddVolumeOutput("INTERMITTENCY_EFF", "LM_gamma_eff", "PRIMITIVE", "LM RE_THETA_T");
      AddVolumeOutput("TURB_INDEX", "Turb_index", "PRIMITIVE", "Turbulence index");
      break;

    case TurbTransModel::NONE:
      break;
  }

  if (config->GetKindTurbModel() != TurbModel::NONE) {
    AddVolumeOutput("EDDY_VISCOSITY", "Eddy_Viscosity", "PRIMITIVE", "Turbulent eddy viscosity");
  }
}

void CFlowOutput::SetVolumeOutputFieldsScalarSource(const CConfig* config) {
  /*--- Only place outputs of the "SOURCE" group for scalar transport here. ---*/

  switch (config->GetKindSpeciesModel()) {
    case SpeciesModel::SPECIES_TRANSPORT:
      if (config->GetPyCustomSource()) {
        for (unsigned short iVar = 0; iVar < config->GetnSpecies(); iVar++) {
          AddVolumeOutput("SPECIES_UDS_" + config->GetSpeciesLabel(iVar),
                          "Species_UDS_" + config->GetSpeciesLabel(iVar), "SOURCE",
                          "Species User Defined Source " + config->GetSpeciesLabel(iVar));
        }
      }
      break;
    case SpeciesModel::FLAMELET: {
      const auto& flameletConfigOptions = config->GetFlameletParsedOptions();
      for (auto iCV = 0u; iCV < flameletConfigOptions.nControlVars; iCV++) {
        const auto& cvSourceName = flameletConfigOptions.cvSourceNames[iCV];
        const auto& cvName = flameletConfigOptions.controllingVariableNames[iCV];
        if (cvSourceName.compare("NULL") != 0)
          AddVolumeOutput("SOURCE_" + cvName, "Source_" + cvName, "SOURCE", "Source " + cvName);
      }
      /*--- no source term for enthalpy ---*/
      /*--- auxiliary species source terms ---*/
      for (auto iReactant = 0u; iReactant < flameletConfigOptions.nUserScalars; iReactant++) {
        const auto& speciesName = flameletConfigOptions.userScalarNames[iReactant];
        AddVolumeOutput("SOURCE_" + speciesName, "Source_" + speciesName, "SOURCE", "Source " + speciesName);
      }
    } break;
    default:
      break;
  }
}

void CFlowOutput::SetVolumeOutputFieldsScalarLookup(const CConfig* config) {
  /*--- Only place outputs of the "LOOKUP" group for scalar transport here. ---*/

  if (config->GetKindSpeciesModel() == SpeciesModel::FLAMELET) {
    const auto& flameletConfigOptions = config->GetFlameletParsedOptions();
    for (auto iLookup = 0u; iLookup < flameletConfigOptions.nLookups; ++iLookup) {
      string strname1 = "lookup_" + flameletConfigOptions.lookupNames[iLookup];
      AddVolumeOutput(flameletConfigOptions.lookupNames[iLookup], strname1, "LOOKUP",
                      flameletConfigOptions.lookupNames[iLookup]);
    }
    AddVolumeOutput("TABLE_MISSES", "Table_misses", "LOOKUP", "Lookup table misses");
  }
}

void CFlowOutput::SetVolumeOutputFieldsScalarMisc(const CConfig* config) {
  /*--- Only place outputs of the group for scalar transport here that do not fit in other categories. ---*/

  if (config->GetSAParsedOptions().bc) {
    AddVolumeOutput("INTERMITTENCY", "gamma_BC", "INTERMITTENCY", "Intermittency");
  }

  // Hybrid RANS-LES
  if (config->GetKindHybridRANSLES() != NO_HYBRIDRANSLES) {
    AddVolumeOutput("DES_LENGTHSCALE", "DES_LengthScale", "DDES", "DES length scale value");
    AddVolumeOutput("WALL_DISTANCE", "Wall_Distance", "DDES", "Wall distance value");
    AddVolumeOutput("LES_SENSOR", "LES_Sensor", "DDES", "LES sensor value");
    if (config->GetSBSParam().stochasticBackscatter) {
      AddVolumeOutput("STOCHSOURCE_X", "StochSource_x", "BACKSCATTER", "x-component of the stochastic source vector");
      AddVolumeOutput("STOCHSOURCE_Y", "StochSource_y", "BACKSCATTER", "y-component of the stochastic source vector");
      AddVolumeOutput("STOCHSOURCE_Z", "StochSource_z", "BACKSCATTER", "z-component of the stochastic source vector");
      AddVolumeOutput("ENERGY_BACKSCATTER_RATIO", "Energy_Backscatter_Ratio", "BACKSCATTER",
                      "Energy backscatter from unresolved to resolved scales (divided by the turbulent dissipation of "
                      "resolved kinetic energy)");
    }
  }

  if (config->GetViscous()) {
    if (nDim == 3) {
      AddVolumeOutput("VORTICITY_X", "Vorticity_x", "VORTEX_IDENTIFICATION", "x-component of the vorticity vector");
      AddVolumeOutput("VORTICITY_Y", "Vorticity_y", "VORTEX_IDENTIFICATION", "y-component of the vorticity vector");
      AddVolumeOutput("VORTICITY_Z", "Vorticity_z", "VORTEX_IDENTIFICATION", "z-component of the vorticity vector");
    } else {
      AddVolumeOutput("VORTICITY", "Vorticity", "VORTEX_IDENTIFICATION", "Value of the vorticity");
    }
    AddVolumeOutput("Q_CRITERION", "Q_Criterion", "VORTEX_IDENTIFICATION", "Value of the Q-Criterion");
  }

  // Timestep info
  AddVolumeOutput("DELTA_TIME", "Delta_Time", "TIMESTEP", "Value of the local timestep for the flow variables");
  AddVolumeOutput("CFL", "CFL", "TIMESTEP", "Value of the local CFL for the flow variables");
  if (config->GetKindTurbModel() != TurbModel::NONE) {
    AddVolumeOutput("TURB_DELTA_TIME", "Turb_Delta_Time", "TIMESTEP",
                    "Value of the local timestep for the turbulence variables");
    AddVolumeOutput("TURB_CFL", "Turb_CFL", "TIMESTEP", "Value of the local CFL for the turbulence variables");
  }
}

void CFlowOutput::LoadVolumeDataScalar(const CConfig* config, const CSolver* const* solver, const CGeometry* geometry,
                                       const unsigned long iPoint) {
  const auto* turbSolver = solver[TURB_SOL];
  const auto* transSolver = solver[TRANS_SOL];
  const auto* nodeFlow = solver[FLOW_SOL]->GetNodes();
  const auto* nodeTurb = (config->GetKindTurbModel() != TurbModel::NONE) ? turbSolver->GetNodes() : nullptr;
  const auto* nodeTrans = (config->GetKindTransModel() != TurbTransModel::NONE) ? transSolver->GetNodes() : nullptr;
  const auto* nodeGeo = geometry->nodes;

  SetVolumeOutputValue("DELTA_TIME", iPoint, nodeFlow->GetDeltaTime(iPoint));
  SetVolumeOutputValue("CFL", iPoint, nodeFlow->GetLocalCFL(iPoint));

  if (config->GetViscous()) {
    if (nDim == 3) {
      SetVolumeOutputValue("VORTICITY_X", iPoint, nodeFlow->GetVorticity(iPoint)[0]);
      SetVolumeOutputValue("VORTICITY_Y", iPoint, nodeFlow->GetVorticity(iPoint)[1]);
      SetVolumeOutputValue("VORTICITY_Z", iPoint, nodeFlow->GetVorticity(iPoint)[2]);
    } else {
      SetVolumeOutputValue("VORTICITY", iPoint, nodeFlow->GetVorticity(iPoint)[2]);
    }
    SetVolumeOutputValue("Q_CRITERION", iPoint, GetQCriterion(nodeFlow->GetVelocityGradient(iPoint)));
  }

  const bool limiter = (config->GetKindSlopeLimitTurb() != LIMITER::NONE);

  switch (TurbModelFamily(config->GetKindTurbModel())) {
    case TurbFamily::SA:
      SetVolumeOutputValue("NU_TILDE", iPoint, nodeTurb->GetSolution(iPoint, 0));
      SetVolumeOutputValue("RES_NU_TILDE", iPoint, turbSolver->linSysRes(iPoint, 0));
      if (limiter) {
        SetVolumeOutputValue("LIMITER_NU_TILDE", iPoint, nodeTurb->GetLimiter(iPoint, 0));
      }
      break;

    case TurbFamily::KW:
      SetVolumeOutputValue("TKE", iPoint, nodeTurb->GetSolution(iPoint, 0));
      SetVolumeOutputValue("DISSIPATION", iPoint, nodeTurb->GetSolution(iPoint, 1));
      SetVolumeOutputValue("RES_TKE", iPoint, turbSolver->linSysRes(iPoint, 0));
      SetVolumeOutputValue("RES_DISSIPATION", iPoint, turbSolver->linSysRes(iPoint, 1));
      if (limiter) {
        SetVolumeOutputValue("LIMITER_TKE", iPoint, nodeTurb->GetLimiter(iPoint, 0));
        SetVolumeOutputValue("LIMITER_DISSIPATION", iPoint, nodeTurb->GetLimiter(iPoint, 1));
      }
      break;

    case TurbFamily::NONE:
      break;
  }

  /*--- If we got here a turbulence model is being used, therefore there is eddy viscosity. ---*/
  if (config->GetKindTurbModel() != TurbModel::NONE) {
    SetVolumeOutputValue("EDDY_VISCOSITY", iPoint, nodeFlow->GetEddyViscosity(iPoint));
    SetVolumeOutputValue("TURB_DELTA_TIME", iPoint, nodeTurb->GetDeltaTime(iPoint));
    SetVolumeOutputValue("TURB_CFL", iPoint, nodeTurb->GetLocalCFL(iPoint));
  }

  if (config->GetSAParsedOptions().bc) {
    SetVolumeOutputValue("INTERMITTENCY", iPoint, nodeTurb->GetIntermittencyEff(iPoint));
  }

  switch (config->GetKindTransModel()) {
    case TurbTransModel::LM:
      SetVolumeOutputValue("INTERMITTENCY", iPoint, nodeTrans->GetSolution(iPoint, 0));
      SetVolumeOutputValue("RE_THETA_T", iPoint, nodeTrans->GetSolution(iPoint, 1));
      SetVolumeOutputValue("INTERMITTENCY_SEP", iPoint, nodeTrans->GetIntermittencySep(iPoint));
      SetVolumeOutputValue("INTERMITTENCY_EFF", iPoint, nodeTrans->GetIntermittencyEff(iPoint));
      SetVolumeOutputValue("TURB_INDEX", iPoint, nodeTurb->GetTurbIndex(iPoint));
      SetVolumeOutputValue("RES_INTERMITTENCY", iPoint, transSolver->linSysRes(iPoint, 0));
      SetVolumeOutputValue("RES_RE_THETA_T", iPoint, transSolver->linSysRes(iPoint, 1));
      break;

    case TurbTransModel::NONE:
      break;
  }

  if (config->GetKindHybridRANSLES() != NO_HYBRIDRANSLES) {
    SetVolumeOutputValue("DES_LENGTHSCALE", iPoint, nodeFlow->GetDESLengthScale(iPoint));
    SetVolumeOutputValue("WALL_DISTANCE", iPoint, nodeGeo->GetWallDistance(iPoint));
    SetVolumeOutputValue("LES_SENSOR", iPoint, nodeFlow->GetLESMode(iPoint));
    if (config->GetSBSParam().stochasticBackscatter) {
      if (config->GetSBSParam().sbsCtau > 0.0) {
        SetVolumeOutputValue("STOCHVAR_X", iPoint, nodeTurb->GetSolution(iPoint, 1));
        SetVolumeOutputValue("STOCHVAR_Y", iPoint, nodeTurb->GetSolution(iPoint, 2));
        SetVolumeOutputValue("STOCHVAR_Z", iPoint, nodeTurb->GetSolution(iPoint, 3));
        SetVolumeOutputValue("RES_STOCHVAR_X", iPoint, turbSolver->linSysRes(iPoint, 1));
        SetVolumeOutputValue("RES_STOCHVAR_Y", iPoint, turbSolver->linSysRes(iPoint, 2));
        SetVolumeOutputValue("RES_STOCHVAR_Z", iPoint, turbSolver->linSysRes(iPoint, 3));
      }
      SetVolumeOutputValue("STOCHSOURCE_X", iPoint, nodeTurb->GetLangevinSourceTerms(iPoint, 0));
      SetVolumeOutputValue("STOCHSOURCE_Y", iPoint, nodeTurb->GetLangevinSourceTerms(iPoint, 1));
      SetVolumeOutputValue("STOCHSOURCE_Z", iPoint, nodeTurb->GetLangevinSourceTerms(iPoint, 2));
      SetVolumeOutputValue("ENERGY_BACKSCATTER_RATIO", iPoint,
                           GetEnergyBackscatterRatio(iPoint, config, nodeFlow, nodeTurb));
    }
  }

  switch (config->GetKindSpeciesModel()) {
    case SpeciesModel::SPECIES_TRANSPORT: {
      const auto nodeSpecies = solver[SPECIES_SOL]->GetNodes();
      for (unsigned short iVar = 0; iVar < config->GetnSpecies(); iVar++) {
        const auto label = config->GetSpeciesLabel(iVar);
        SetVolumeOutputValue("SPECIES_" + label, iPoint, nodeSpecies->GetSolution(iPoint, iVar));
        SetVolumeOutputValue("RES_SPECIES_" + label, iPoint, solver[SPECIES_SOL]->linSysRes(iPoint, iVar));
        SetVolumeOutputValue("DIFFUSIVITY_" + label, iPoint, nodeSpecies->GetDiffusivity(iPoint, iVar));
        if (config->GetCanteraCombustion())
          SetVolumeOutputValue("CHEMICAL_SOURCE_TERM_" + label, iPoint,
                               nodeSpecies->GetChemicalSourceTerm(iPoint, iVar));
        if (config->GetKindSlopeLimitSpecies() != LIMITER::NONE)
          SetVolumeOutputValue("LIMITER_SPECIES_" + label, iPoint, nodeSpecies->GetLimiter(iPoint, iVar));
        if (config->GetPyCustomSource())
          SetVolumeOutputValue("SPECIES_UDS_" + label, iPoint, nodeSpecies->GetUserDefinedSource()(iPoint, iVar));
      }
      if (config->GetCanteraCombustion())
        SetVolumeOutputValue("HEAT_RELEASE", iPoint, nodeSpecies->GetHeatRelease(iPoint));
      break;
    }

    case SpeciesModel::FLAMELET: {
      const auto nodeSpecies = solver[SPECIES_SOL]->GetNodes();
      const auto& flameletConfigOptions = config->GetFlameletParsedOptions();
      /*--- Controlling variables transport equations. ---*/
      for (auto iCV = 0u; iCV < flameletConfigOptions.nControlVars; iCV++) {
        const auto& cvName = flameletConfigOptions.controllingVariableNames[iCV];
        SetVolumeOutputValue(cvName, iPoint, nodeSpecies->GetSolution(iPoint, iCV));
        SetVolumeOutputValue("RES_" + cvName, iPoint, solver[SPECIES_SOL]->linSysRes(iPoint, iCV));
        const auto& sourceName = flameletConfigOptions.cvSourceNames[iCV];
        if (sourceName.compare("NULL") != 0)
          SetVolumeOutputValue("SOURCE_" + cvName, iPoint, nodeSpecies->GetScalarSources(iPoint)[iCV]);
      }
      /*--- auxiliary species transport equations ---*/
      for (unsigned short iScalar = 0; iScalar < flameletConfigOptions.nUserScalars; iScalar++) {
        const auto& scalarName = flameletConfigOptions.userScalarNames[iScalar];
        SetVolumeOutputValue(scalarName, iPoint,
                             nodeSpecies->GetSolution(iPoint, flameletConfigOptions.nControlVars + iScalar));
        SetVolumeOutputValue("SOURCE_" + scalarName, iPoint,
                             nodeSpecies->GetScalarSources(iPoint)[flameletConfigOptions.nControlVars + iScalar]);
        SetVolumeOutputValue("RES_" + scalarName, iPoint,
                             solver[SPECIES_SOL]->linSysRes(iPoint, flameletConfigOptions.nControlVars + iScalar));
      }

      if (config->GetKindSlopeLimitSpecies() != LIMITER::NONE) {
        /*--- Limiter for controlling variable transport equations. ---*/
        for (auto iCV = 0u; iCV < flameletConfigOptions.nControlVars; iCV++) {
          const auto& cvName = flameletConfigOptions.controllingVariableNames[iCV];
          SetVolumeOutputValue("LIMITER_" + cvName, iPoint, nodeSpecies->GetLimiter(iPoint, iCV));
        }
        /*--- limiter for auxiliary species transport equations ---*/
        for (unsigned short iScalar = 0; iScalar < flameletConfigOptions.nUserScalars; iScalar++) {
          const auto& scalarName = flameletConfigOptions.userScalarNames[iScalar];
          SetVolumeOutputValue("LIMITER_" + scalarName, iPoint,
                               nodeSpecies->GetLimiter(iPoint, flameletConfigOptions.nControlVars + iScalar));
        }
      }

      /*--- variables that we look up from the LUT ---*/
      for (int iLookup = 0; iLookup < flameletConfigOptions.nLookups; ++iLookup) {
        if (flameletConfigOptions.lookupNames[iLookup] != "NULL")
          SetVolumeOutputValue(flameletConfigOptions.lookupNames[iLookup], iPoint,
                               nodeSpecies->GetScalarLookups(iPoint)[iLookup]);
      }

      SetVolumeOutputValue("TABLE_MISSES", iPoint, nodeSpecies->GetTableMisses(iPoint));

    } break;
    case SpeciesModel::NONE:
      break;
  }
}

void CFlowOutput::LoadSurfaceData(CConfig* config, CGeometry* geometry, CSolver** solver, unsigned long iPoint,
                                  unsigned short iMarker, unsigned long iVertex) {
  if (!config->GetViscousWall(iMarker)) return;

  const auto heatSol =
      (config->GetKindRegime() == EnumRegime::INCOMPRESSIBLE) && config->GetWeaklyCoupledHeat() ? HEAT_SOL : FLOW_SOL;

  SetVolumeOutputValue("SKIN_FRICTION-X", iPoint, solver[FLOW_SOL]->GetCSkinFriction(iMarker, iVertex, 0));
  SetVolumeOutputValue("SKIN_FRICTION-Y", iPoint, solver[FLOW_SOL]->GetCSkinFriction(iMarker, iVertex, 1));
  if (nDim == 3)
    SetVolumeOutputValue("SKIN_FRICTION-Z", iPoint, solver[FLOW_SOL]->GetCSkinFriction(iMarker, iVertex, 2));
  SetVolumeOutputValue("HEAT_FLUX", iPoint, solver[heatSol]->GetHeatFlux(iMarker, iVertex));
  SetVolumeOutputValue("Y_PLUS", iPoint, solver[FLOW_SOL]->GetYPlus(iMarker, iVertex));

  if (config->GetTimeDomain()) {
    SetAvgVolumeOutputValue("MEAN_SKIN_FRICTION-X", iPoint, solver[FLOW_SOL]->GetCSkinFriction(iMarker, iVertex, 0));
    SetAvgVolumeOutputValue("MEAN_SKIN_FRICTION-Y", iPoint, solver[FLOW_SOL]->GetCSkinFriction(iMarker, iVertex, 1));
    if (nDim == 3)
      SetAvgVolumeOutputValue("MEAN_SKIN_FRICTION-Z", iPoint, solver[FLOW_SOL]->GetCSkinFriction(iMarker, iVertex, 2));
  }
}

void CFlowOutput::AddAerodynamicCoefficients(const CConfig* config) {
  /// BEGIN_GROUP: AERO_COEFF, DESCRIPTION: Sum of the aerodynamic coefficients and forces on all surfaces (markers) set
  /// with MARKER_MONITORING. DESCRIPTION: Reference force for aerodynamic coefficients
  AddHistoryOutput("REFERENCE_FORCE", "RefForce", ScreenOutputFormat::FIXED, "AERO_COEFF",
                   "Reference force used to compute aerodynamic coefficients", HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Drag coefficient
  AddHistoryOutput("DRAG", "CD", ScreenOutputFormat::FIXED, "AERO_COEFF",
                   "Total drag coefficient on all surfaces set with MARKER_MONITORING", HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Lift coefficient
  AddHistoryOutput("LIFT", "CL", ScreenOutputFormat::FIXED, "AERO_COEFF",
                   "Total lift coefficient on all surfaces set with MARKER_MONITORING", HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Sideforce coefficient
  AddHistoryOutput("SIDEFORCE", "CSF", ScreenOutputFormat::FIXED, "AERO_COEFF",
                   "Total sideforce coefficient on all surfaces set with MARKER_MONITORING",
                   HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Moment around the x-axis
  AddHistoryOutput("MOMENT_X", "CMx", ScreenOutputFormat::FIXED, "AERO_COEFF",
                   "Total momentum x-component on all surfaces set with MARKER_MONITORING",
                   HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Moment around the y-axis
  AddHistoryOutput("MOMENT_Y", "CMy", ScreenOutputFormat::FIXED, "AERO_COEFF",
                   "Total momentum y-component on all surfaces set with MARKER_MONITORING",
                   HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Moment around the z-axis
  AddHistoryOutput("MOMENT_Z", "CMz", ScreenOutputFormat::FIXED, "AERO_COEFF",
                   "Total momentum z-component on all surfaces set with MARKER_MONITORING",
                   HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Force in x direction
  AddHistoryOutput("FORCE_X", "CFx", ScreenOutputFormat::FIXED, "AERO_COEFF",
                   "Total force x-component on all surfaces set with MARKER_MONITORING", HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Force in y direction
  AddHistoryOutput("FORCE_Y", "CFy", ScreenOutputFormat::FIXED, "AERO_COEFF",
                   "Total force y-component on all surfaces set with MARKER_MONITORING", HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Force in z direction
  AddHistoryOutput("FORCE_Z", "CFz", ScreenOutputFormat::FIXED, "AERO_COEFF",
                   "Total force z-component on all surfaces set with MARKER_MONITORING", HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Lift-to-drag ratio
  AddHistoryOutput("EFFICIENCY", "CEff", ScreenOutputFormat::FIXED, "AERO_COEFF",
                   "Total lift-to-drag ratio on all surfaces set with MARKER_MONITORING",
                   HistoryFieldType::COEFFICIENT);
  /// END_GROUP

  /// BEGIN_GROUP: AERO_COEFF_SURF, DESCRIPTION: Aerodynamic coefficients and forces per surface.
  vector<string> markerMonitoring;
  for (unsigned short iMarkerMonitoring = 0; iMarkerMonitoring < config->GetnMarkerMonitoring(); iMarkerMonitoring++) {
    markerMonitoring.push_back(config->GetMarkerMonitoringTagBound(iMarkerMonitoring));
  }
  /// DESCRIPTION: Drag coefficient
  AddHistoryOutputPerSurface("DRAG_ON_SURFACE", "CD", ScreenOutputFormat::FIXED, "AERO_COEFF_SURF", markerMonitoring,
                             HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Lift coefficient
  AddHistoryOutputPerSurface("LIFT_ON_SURFACE", "CL", ScreenOutputFormat::FIXED, "AERO_COEFF_SURF", markerMonitoring,
                             HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Sideforce coefficient
  AddHistoryOutputPerSurface("SIDEFORCE_ON_SURFACE", "CSF", ScreenOutputFormat::FIXED, "AERO_COEFF_SURF",
                             markerMonitoring, HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Moment around the x-axis
  AddHistoryOutputPerSurface("MOMENT-X_ON_SURFACE", "CMx", ScreenOutputFormat::FIXED, "AERO_COEFF_SURF",
                             markerMonitoring, HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Moment around the y-axis
  AddHistoryOutputPerSurface("MOMENT-Y_ON_SURFACE", "CMy", ScreenOutputFormat::FIXED, "AERO_COEFF_SURF",
                             markerMonitoring, HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Moment around the z-axis
  AddHistoryOutputPerSurface("MOMENT-Z_ON_SURFACE", "CMz", ScreenOutputFormat::FIXED, "AERO_COEFF_SURF",
                             markerMonitoring, HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Force in x direction
  AddHistoryOutputPerSurface("FORCE-X_ON_SURFACE", "CFx", ScreenOutputFormat::FIXED, "AERO_COEFF_SURF",
                             markerMonitoring, HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Force in y direction
  AddHistoryOutputPerSurface("FORCE-Y_ON_SURFACE", "CFy", ScreenOutputFormat::FIXED, "AERO_COEFF_SURF",
                             markerMonitoring, HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Force in z direction
  AddHistoryOutputPerSurface("FORCE-Z_ON_SURFACE", "CFz", ScreenOutputFormat::FIXED, "AERO_COEFF_SURF",
                             markerMonitoring, HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Lift-to-drag ratio
  AddHistoryOutputPerSurface("EFFICIENCY_ON_SURFACE", "CEff", ScreenOutputFormat::FIXED, "AERO_COEFF_SURF",
                             markerMonitoring, HistoryFieldType::COEFFICIENT);
  /// END_GROUP

  /// DESCRIPTION: Angle of attack
  AddHistoryOutput("AOA", "AoA", ScreenOutputFormat::FIXED, "AOA", "Angle of attack");

  AddHistoryOutput("COMBO", "ComboObj", ScreenOutputFormat::SCIENTIFIC, "COMBO", "Combined obj. function value.",
                   HistoryFieldType::COEFFICIENT);
  // CUSTOM_OBJFUNC is added here so historyMap.py knows how to get its
  // value, the actual output is COMBO.
  if (false)
    AddHistoryOutput("CUSTOM_OBJFUNC", "ComboObj", ScreenOutputFormat::SCIENTIFIC, "COMBO",
                     "Custom obj. function value.", HistoryFieldType::COEFFICIENT);
}

void CFlowOutput::SetAerodynamicCoefficients(const CConfig* config, const CSolver* flowSolver) {
  SetHistoryOutputValue("REFERENCE_FORCE", flowSolver->GetAeroCoeffsReferenceForce());
  SetHistoryOutputValue("DRAG", flowSolver->GetTotalCD());
  SetHistoryOutputValue("LIFT", flowSolver->GetTotalCL());
  if (nDim == 3) SetHistoryOutputValue("SIDEFORCE", flowSolver->GetTotalCSF());
  if (nDim == 3) {
    SetHistoryOutputValue("MOMENT_X", flowSolver->GetTotalCMx());
    SetHistoryOutputValue("MOMENT_Y", flowSolver->GetTotalCMy());
  }
  SetHistoryOutputValue("MOMENT_Z", flowSolver->GetTotalCMz());
  SetHistoryOutputValue("FORCE_X", flowSolver->GetTotalCFx());
  SetHistoryOutputValue("FORCE_Y", flowSolver->GetTotalCFy());
  if (nDim == 3) SetHistoryOutputValue("FORCE_Z", flowSolver->GetTotalCFz());
  SetHistoryOutputValue("EFFICIENCY", flowSolver->GetTotalCEff());

  for (unsigned short iMarkerMonitoring = 0; iMarkerMonitoring < config->GetnMarkerMonitoring(); iMarkerMonitoring++) {
    SetHistoryOutputPerSurfaceValue("DRAG_ON_SURFACE", flowSolver->GetSurfaceCD(iMarkerMonitoring), iMarkerMonitoring);
    SetHistoryOutputPerSurfaceValue("LIFT_ON_SURFACE", flowSolver->GetSurfaceCL(iMarkerMonitoring), iMarkerMonitoring);
    if (nDim == 3)
      SetHistoryOutputPerSurfaceValue("SIDEFORCE_ON_SURFACE", flowSolver->GetSurfaceCSF(iMarkerMonitoring),
                                      iMarkerMonitoring);
    if (nDim == 3) {
      SetHistoryOutputPerSurfaceValue("MOMENT-X_ON_SURFACE", flowSolver->GetSurfaceCMx(iMarkerMonitoring),
                                      iMarkerMonitoring);
      SetHistoryOutputPerSurfaceValue("MOMENT-Y_ON_SURFACE", flowSolver->GetSurfaceCMy(iMarkerMonitoring),
                                      iMarkerMonitoring);
    }
    SetHistoryOutputPerSurfaceValue("MOMENT-Z_ON_SURFACE", flowSolver->GetSurfaceCMz(iMarkerMonitoring),
                                    iMarkerMonitoring);
    SetHistoryOutputPerSurfaceValue("FORCE-X_ON_SURFACE", flowSolver->GetSurfaceCFx(iMarkerMonitoring),
                                    iMarkerMonitoring);
    SetHistoryOutputPerSurfaceValue("FORCE-Y_ON_SURFACE", flowSolver->GetSurfaceCFy(iMarkerMonitoring),
                                    iMarkerMonitoring);
    if (nDim == 3)
      SetHistoryOutputPerSurfaceValue("FORCE-Z_ON_SURFACE", flowSolver->GetSurfaceCFz(iMarkerMonitoring),
                                      iMarkerMonitoring);

    SetHistoryOutputPerSurfaceValue("EFFICIENCY_ON_SURFACE", flowSolver->GetSurfaceCEff(iMarkerMonitoring),
                                    iMarkerMonitoring);
    if (config->GetAeroelasticSimulation()) {
      SetHistoryOutputPerSurfaceValue("PITCH", config->GetAeroelasticPitch(iMarkerMonitoring), iMarkerMonitoring);
      SetHistoryOutputPerSurfaceValue("PLUNGE", config->GetAeroelasticPlunge(iMarkerMonitoring), iMarkerMonitoring);
    }
  }

  SetHistoryOutputValue("AOA", config->GetAoA());
}

void CFlowOutput::AddHeatCoefficients(const CConfig* config) {
  if (!config->GetViscous()) return;

  /// BEGIN_GROUP: HEAT, DESCRIPTION: Heat coefficients on all surfaces set with MARKER_MONITORING.
  /// DESCRIPTION: Total heatflux
  AddHistoryOutput("TOTAL_HEATFLUX", "HF", ScreenOutputFormat::SCIENTIFIC, "HEAT",
                   "Total heatflux on all surfaces set with MARKER_MONITORING.", HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: Maximal heatflux
  AddHistoryOutput("MAXIMUM_HEATFLUX", "maxHF", ScreenOutputFormat::SCIENTIFIC, "HEAT",
                   "Maximum heatflux across all surfaces set with MARKER_MONITORING.", HistoryFieldType::COEFFICIENT);

  vector<string> markerMonitoring;
  markerMonitoring.reserve(config->GetnMarkerMonitoring());
  for (auto iMarker = 0u; iMarker < config->GetnMarkerMonitoring(); iMarker++) {
    markerMonitoring.push_back(config->GetMarkerMonitoringTagBound(iMarker));
  }
  /// DESCRIPTION:  Total heatflux
  AddHistoryOutputPerSurface("TOTAL_HEATFLUX_ON_SURFACE", "HF", ScreenOutputFormat::SCIENTIFIC, "HEAT_SURF",
                             markerMonitoring, HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION:  Total heatflux
  AddHistoryOutputPerSurface("MAXIMUM_HEATFLUX_ON_SURFACE", "maxHF", ScreenOutputFormat::SCIENTIFIC, "HEAT_SURF",
                             markerMonitoring, HistoryFieldType::COEFFICIENT);
  /// END_GROUP
}

void CFlowOutput::SetHeatCoefficients(const CConfig* config, const CSolver* flowSolver) {
  if (!config->GetViscous()) return;

  SetHistoryOutputValue("TOTAL_HEATFLUX", flowSolver->GetTotalHeatFlux());
  SetHistoryOutputValue("MAXIMUM_HEATFLUX", flowSolver->GetTotalMaxHeatFlux());

  for (auto iMarker = 0u; iMarker < config->GetnMarkerMonitoring(); iMarker++) {
    SetHistoryOutputPerSurfaceValue("TOTAL_HEATFLUX_ON_SURFACE", flowSolver->GetSurfaceHFVisc(iMarker), iMarker);
    SetHistoryOutputPerSurfaceValue("MAXIMUM_HEATFLUX_ON_SURFACE", flowSolver->GetSurfaceMaxHFVisc(iMarker), iMarker);
  }
}

void CFlowOutput::AddRotatingFrameCoefficients() {
  /// BEGIN_GROUP: ROTATING_FRAME, DESCRIPTION: Coefficients related to a rotating frame of reference.
  /// DESCRIPTION: Merit
  AddHistoryOutput("FIGURE_OF_MERIT", "CMerit", ScreenOutputFormat::SCIENTIFIC, "ROTATING_FRAME", "Thrust over torque",
                   HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: CT
  AddHistoryOutput("THRUST", "CT", ScreenOutputFormat::SCIENTIFIC, "ROTATING_FRAME", "Thrust coefficient",
                   HistoryFieldType::COEFFICIENT);
  /// DESCRIPTION: CQ
  AddHistoryOutput("TORQUE", "CQ", ScreenOutputFormat::SCIENTIFIC, "ROTATING_FRAME", "Torque coefficient",
                   HistoryFieldType::COEFFICIENT);
  /// END_GROUP
}

void CFlowOutput::SetRotatingFrameCoefficients(const CSolver* flowSolver) {
  SetHistoryOutputValue("THRUST", flowSolver->GetTotalCT());
  SetHistoryOutputValue("TORQUE", flowSolver->GetTotalCQ());
  SetHistoryOutputValue("FIGURE_OF_MERIT", flowSolver->GetTotalCMerit());
}

void CFlowOutput::AddCpInverseDesignOutput() {
  AddHistoryOutput("INVERSE_DESIGN_PRESSURE", "Cp_Diff", ScreenOutputFormat::FIXED, "CP_DIFF",
                   "Cp difference for inverse design", HistoryFieldType::COEFFICIENT);
}

void CFlowOutput::SetCpInverseDesign(CSolver* solver, const CGeometry* geometry, const CConfig* config) {
  /*--- Prepare to read the surface pressure files (CSV) ---*/

  const auto surfCpFilename = config->GetUnsteadyFileName("TargetCp", curTimeIter, ".dat");

  /*--- Read the surface pressure file, on the first inner iteration. ---*/

  ifstream surfaceFile;
  surfaceFile.open(surfCpFilename);

  if (!surfaceFile.good()) {
    solver->SetTotalCpDiff(0.0);
    SetHistoryOutputValue("INVERSE_DESIGN_PRESSURE", 0.0);
    return;
  }

  if ((config->GetInnerIter() == 0) || config->GetDiscreteAdjoint()) {
    string textLine;
    getline(surfaceFile, textLine);

    while (getline(surfaceFile, textLine)) {
      /*--- remove commas ---*/
      for (auto& c : textLine)
        if (c == ',') c = ' ';
      stringstream pointLine(textLine);

      /*--- parse line ---*/
      unsigned long iPointGlobal;
      su2double xCoord, yCoord, zCoord = 0, pressure, pressureCoeff;

      pointLine >> iPointGlobal >> xCoord >> yCoord;
      if (nDim == 3) pointLine >> zCoord;
      pointLine >> pressure >> pressureCoeff;

      const auto iPoint = geometry->GetGlobalToLocalPoint(iPointGlobal);

      /*--- If the point is on this rank set the cp to associated vertices
       *    (one point may be shared by multiple vertices). ---*/
      if (iPoint >= 0) {
        bool set = false;
        for (auto iMarker = 0u; iMarker < geometry->GetnMarker(); ++iMarker) {
          const auto iVertex = geometry->nodes->GetVertex(iPoint, iMarker);

          if (iVertex >= 0) {
            solver->SetCPressureTarget(iMarker, iVertex, pressureCoeff);
            set = true;
          }
        }
        if (!set)
          cout << "WARNING: In file " << surfCpFilename << ", point " << iPointGlobal << " is not a vertex." << endl;
      }
    }
  }

  /*--- Compute the pressure difference. ---*/

  su2double pressDiff = 0.0;

  for (auto iMarker = 0u; iMarker < geometry->GetnMarker(); ++iMarker) {
    const auto boundary = config->GetMarkerAllKindBC(iMarker);

    if (config->GetSolidWall(iMarker) || (boundary == NEARFIELD_BOUNDARY)) {
      for (auto iVertex = 0ul; iVertex < geometry->GetnVertex(iMarker); iVertex++) {
        const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
        if (!geometry->nodes->GetDomain(iPoint)) continue;

        const auto cp = solver->GetCPressure(iMarker, iVertex);
        const auto cpTarget = solver->GetCPressureTarget(iMarker, iVertex);

        const auto normal = geometry->vertex[iMarker][iVertex]->GetNormal();
        const auto area = GeometryToolbox::Norm(nDim, normal);

        pressDiff += area * pow(cpTarget - cp, 2);
      }
    }
  }
  su2double tmp = pressDiff;
  SU2_MPI::Allreduce(&tmp, &pressDiff, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

  /*--- Update the total cp difference coeffient. ---*/

  solver->SetTotalCpDiff(pressDiff);
  SetHistoryOutputValue("INVERSE_DESIGN_PRESSURE", pressDiff);
}

void CFlowOutput::AddNearfieldInverseDesignOutput() {
  AddHistoryOutput("EQUIVALENT_AREA", "CEquiv_Area", ScreenOutputFormat::SCIENTIFIC, "EQUIVALENT_AREA",
                   "Equivalent area", HistoryFieldType::COEFFICIENT);
}

void CFlowOutput::SetNearfieldInverseDesign(CSolver* solver, const CGeometry* geometry, const CConfig* config) {
  ofstream equivAreaFile;
  su2double auxXCoord, auxYCoord, auxZCoord, inverseDesign = 0.0, deltaX, coordI, coordJ, jp1Coord, *coord = nullptr,
                                             meanFunction, *faceNormal = nullptr, auxArea, auxPress, jFunction,
                                             jp1Function;
  unsigned long iPoint, auxPoint, auxDomain;
  ofstream nearFieldEAFile;
  ifstream targetEAFile;

  const su2double xCoordBeginOF = config->GetEAIntLimit(0);
  const su2double xCoordEndOF = config->GetEAIntLimit(1);

  const su2double aoA = -(config->GetAoA() * PI_NUMBER / 180.0);
  const su2double eaScaleFactor = config->GetEAScaleFactor();  // The EA Obj. Func. should be ~ force based Obj. Func.

  const su2double mach = config->GetMach();
  const su2double gamma = config->GetGamma();
  const su2double beta = sqrt(mach * mach - 1.0);
  const su2double rPlane = fabs(config->GetEAIntLimit(2));
  const su2double pressureInf = config->GetPressureFreeStreamND();

  const su2double factor = 4.0 * sqrt(2.0 * beta * rPlane) / (gamma * pressureInf * mach * mach);

  if (rank == MASTER_NODE) cout << "Writing Equivalent Area files." << endl;

  vector<unsigned long> bufferReceiveNVertex;
  if (rank == MASTER_NODE) {
    bufferReceiveNVertex.resize(size);
  }

  /*--- Compute the total number of points of the near-field ghost nodes ---*/

  unsigned long nLocalVertexNearField = 0;
  for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++)
    if (config->GetMarkerAllKindBC(iMarker) == NEARFIELD_BOUNDARY)
      for (unsigned long iVertex = 0; iVertex < geometry->GetnVertex(iMarker); iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
        faceNormal = geometry->vertex[iMarker][iVertex]->GetNormal();
        coord = geometry->nodes->GetCoord(iPoint);

        if (geometry->nodes->GetDomain(iPoint))
          if ((faceNormal[nDim - 1] > 0.0) && (coord[nDim - 1] < 0.0)) nLocalVertexNearField++;
      }

  /*--- Send Near-Field vertex information --*/
  unsigned long maxLocalVertexNearField, nVertexNearField;

  SU2_MPI::Allreduce(&nLocalVertexNearField, &nVertexNearField, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&nLocalVertexNearField, &maxLocalVertexNearField, 1, MPI_UNSIGNED_LONG, MPI_MAX,
                     SU2_MPI::GetComm());
  SU2_MPI::Gather(&nLocalVertexNearField, 1, MPI_UNSIGNED_LONG, bufferReceiveNVertex.data(), 1, MPI_UNSIGNED_LONG,
                  MASTER_NODE, SU2_MPI::GetComm());

  vector<su2double> bufferSendXcoord(maxLocalVertexNearField, 0.0);
  vector<su2double> bufferSendYcoord(maxLocalVertexNearField, 0.0);
  vector<su2double> bufferSendZcoord(maxLocalVertexNearField, 0.0);
  vector<unsigned long> bufferSendIdPoint(maxLocalVertexNearField, 0);
  vector<su2double> bufferSendPressure(maxLocalVertexNearField, 0.0);
  vector<su2double> bufferSendFaceArea(maxLocalVertexNearField, 0.0);

  vector<su2double> bufferReceiveXcoord;
  vector<su2double> bufferReceiveYcoord;
  vector<su2double> bufferReceiveZcoord;
  vector<unsigned long> bufferReceiveIdPoint;
  vector<su2double> bufferReceivePressure;
  vector<su2double> bufferReceiveFaceArea;

  if (rank == MASTER_NODE) {
    bufferReceiveXcoord.resize(size * maxLocalVertexNearField);
    bufferReceiveYcoord.resize(size * maxLocalVertexNearField);
    bufferReceiveZcoord.resize(size * maxLocalVertexNearField);
    bufferReceiveIdPoint.resize(size * maxLocalVertexNearField);
    bufferReceivePressure.resize(size * maxLocalVertexNearField);
    bufferReceiveFaceArea.resize(size * maxLocalVertexNearField);
  }

  const auto nBufferXcoord = maxLocalVertexNearField;
  const auto nBufferYcoord = maxLocalVertexNearField;
  const auto nBufferZcoord = maxLocalVertexNearField;
  const auto nBufferIdPoint = maxLocalVertexNearField;
  const auto nBufferPressure = maxLocalVertexNearField;
  const auto nBufferFaceArea = maxLocalVertexNearField;

  /*--- Copy coordinates, index points, and pressures to the auxiliar vector --*/

  nLocalVertexNearField = 0;
  for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++)
    if (config->GetMarkerAllKindBC(iMarker) == NEARFIELD_BOUNDARY)
      for (unsigned long iVertex = 0; iVertex < geometry->GetnVertex(iMarker); iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
        faceNormal = geometry->vertex[iMarker][iVertex]->GetNormal();
        coord = geometry->nodes->GetCoord(iPoint);

        if (geometry->nodes->GetDomain(iPoint))
          if ((faceNormal[nDim - 1] > 0.0) && (coord[nDim - 1] < 0.0)) {
            bufferSendIdPoint[nLocalVertexNearField] = iPoint;
            bufferSendXcoord[nLocalVertexNearField] = geometry->nodes->GetCoord(iPoint, 0);
            bufferSendYcoord[nLocalVertexNearField] = geometry->nodes->GetCoord(iPoint, 1);
            if (nDim == 3) {
              bufferSendZcoord[nLocalVertexNearField] = geometry->nodes->GetCoord(iPoint, 2);
            }
            bufferSendPressure[nLocalVertexNearField] = solver->GetNodes()->GetPressure(iPoint);
            bufferSendFaceArea[nLocalVertexNearField] = fabs(faceNormal[nDim - 1]);
            nLocalVertexNearField++;
          }
      }

  /*--- Send all the information --*/

  SU2_MPI::Gather(bufferSendXcoord.data(), nBufferXcoord, MPI_DOUBLE, bufferReceiveXcoord.data(), nBufferXcoord,
                  MPI_DOUBLE, MASTER_NODE, SU2_MPI::GetComm());
  SU2_MPI::Gather(bufferSendYcoord.data(), nBufferYcoord, MPI_DOUBLE, bufferReceiveYcoord.data(), nBufferYcoord,
                  MPI_DOUBLE, MASTER_NODE, SU2_MPI::GetComm());
  SU2_MPI::Gather(bufferSendZcoord.data(), nBufferZcoord, MPI_DOUBLE, bufferReceiveZcoord.data(), nBufferZcoord,
                  MPI_DOUBLE, MASTER_NODE, SU2_MPI::GetComm());
  SU2_MPI::Gather(bufferSendIdPoint.data(), nBufferIdPoint, MPI_UNSIGNED_LONG, bufferReceiveIdPoint.data(),
                  nBufferIdPoint, MPI_UNSIGNED_LONG, MASTER_NODE, SU2_MPI::GetComm());
  SU2_MPI::Gather(bufferSendPressure.data(), nBufferPressure, MPI_DOUBLE, bufferReceivePressure.data(), nBufferPressure,
                  MPI_DOUBLE, MASTER_NODE, SU2_MPI::GetComm());
  SU2_MPI::Gather(bufferSendFaceArea.data(), nBufferFaceArea, MPI_DOUBLE, bufferReceiveFaceArea.data(), nBufferFaceArea,
                  MPI_DOUBLE, MASTER_NODE, SU2_MPI::GetComm());

  if (rank == MASTER_NODE) {
    vector<su2double> xcoord(nVertexNearField);
    vector<su2double> ycoord(nVertexNearField);
    vector<su2double> zcoord(nVertexNearField);
    vector<short> azimuthalAngle(nVertexNearField);
    vector<unsigned long> idPoint(nVertexNearField);
    vector<unsigned long> idDomain(nVertexNearField);
    vector<su2double> pressure(nVertexNearField);
    vector<su2double> faceArea(nVertexNearField);
    vector<su2double> equivArea(nVertexNearField);
    vector<su2double> targetArea(nVertexNearField);
    vector<su2double> nearFieldWeight(nVertexNearField);
    vector<su2double> weight(nVertexNearField);

    nVertexNearField = 0;
    for (int iProcessor = 0; iProcessor < size; iProcessor++) {
      for (unsigned long iVertex = 0; iVertex < bufferReceiveNVertex[iProcessor]; iVertex++) {
        xcoord[nVertexNearField] = bufferReceiveXcoord[iProcessor * maxLocalVertexNearField + iVertex];
        ycoord[nVertexNearField] = bufferReceiveYcoord[iProcessor * maxLocalVertexNearField + iVertex];

        if (nDim == 2) {
          azimuthalAngle[nVertexNearField] = 0;
        }

        if (nDim == 3) {
          zcoord[nVertexNearField] = bufferReceiveZcoord[iProcessor * maxLocalVertexNearField + iVertex];

          /*--- Rotate the nearfield cylinder  ---*/

          su2double ycoordRot = ycoord[nVertexNearField];
          su2double zcoordRot = xcoord[nVertexNearField] * sin(aoA) + zcoord[nVertexNearField] * cos(aoA);

          /*--- Compute the Azimuthal angle ---*/

          su2double angleDouble = fabs(atan(-ycoordRot / zcoordRot) * 180.0 / PI_NUMBER);

          /*--- Fix an azimuthal line due to misalignments of the near-field ---*/

          su2double fixAzimuthalLine = config->GetFixAzimuthalLine();

          if ((angleDouble >= fixAzimuthalLine - 0.1) && (angleDouble <= fixAzimuthalLine + 0.1))
            angleDouble = fixAzimuthalLine - 0.1;

          const auto angleInt = SU2_TYPE::Short(floor(angleDouble + 0.5));

          if (angleInt >= 0)
            azimuthalAngle[nVertexNearField] = angleInt;
          else
            azimuthalAngle[nVertexNearField] = 180 + angleInt;
        }

        if (azimuthalAngle[nVertexNearField] <= 60) {
          idPoint[nVertexNearField] = bufferReceiveIdPoint[iProcessor * maxLocalVertexNearField + iVertex];
          pressure[nVertexNearField] = bufferReceivePressure[iProcessor * maxLocalVertexNearField + iVertex];
          faceArea[nVertexNearField] = bufferReceiveFaceArea[iProcessor * maxLocalVertexNearField + iVertex];
          idDomain[nVertexNearField] = iProcessor;
          nVertexNearField++;
        }
      }
    }

    vector<short> phiAngleList;
    vector<short>::iterator iterPhiAngleList;

    for (unsigned long iVertex = 0; iVertex < nVertexNearField; iVertex++)
      phiAngleList.push_back(azimuthalAngle[iVertex]);

    sort(phiAngleList.begin(), phiAngleList.end());
    iterPhiAngleList = unique(phiAngleList.begin(), phiAngleList.end());
    phiAngleList.resize(iterPhiAngleList - phiAngleList.begin());

    /*--- Create vectors and distribute the values among the different PhiAngle queues ---*/

    vector<vector<su2double> > xcoordPhiAngle(phiAngleList.size());
    vector<vector<su2double> > ycoordPhiAngle(phiAngleList.size());
    vector<vector<su2double> > zcoordPhiAngle(phiAngleList.size());
    vector<vector<unsigned long> > idPointPhiAngle(phiAngleList.size());
    vector<vector<unsigned long> > idDomainPhiAngle(phiAngleList.size());
    vector<vector<su2double> > pressurePhiAngle(phiAngleList.size());
    vector<vector<su2double> > faceAreaPhiAngle(phiAngleList.size());
    vector<vector<su2double> > equivAreaPhiAngle(phiAngleList.size());
    vector<vector<su2double> > targetAreaPhiAngle(phiAngleList.size());
    vector<vector<su2double> > nearFieldWeightPhiAngle(phiAngleList.size());
    vector<vector<su2double> > weightPhiAngle(phiAngleList.size());

    /*--- Distribute the values among the different PhiAngles ---*/

    for (unsigned long iVertex = 0; iVertex < nVertexNearField; iVertex++)
      for (unsigned short iPhiAngle = 0; iPhiAngle < phiAngleList.size(); iPhiAngle++)
        if (azimuthalAngle[iVertex] == phiAngleList[iPhiAngle]) {
          xcoordPhiAngle[iPhiAngle].push_back(xcoord[iVertex]);
          ycoordPhiAngle[iPhiAngle].push_back(ycoord[iVertex]);
          zcoordPhiAngle[iPhiAngle].push_back(zcoord[iVertex]);
          idPointPhiAngle[iPhiAngle].push_back(idPoint[iVertex]);
          idDomainPhiAngle[iPhiAngle].push_back(idDomain[iVertex]);
          pressurePhiAngle[iPhiAngle].push_back(pressure[iVertex]);
          faceAreaPhiAngle[iPhiAngle].push_back(faceArea[iVertex]);
          equivAreaPhiAngle[iPhiAngle].push_back(equivArea[iVertex]);
          targetAreaPhiAngle[iPhiAngle].push_back(targetArea[iVertex]);
          nearFieldWeightPhiAngle[iPhiAngle].push_back(nearFieldWeight[iVertex]);
          weightPhiAngle[iPhiAngle].push_back(weight[iVertex]);
        }

    /*--- Order the arrays (x Coordinate, pressure, Point, and Domain) ---*/

    for (unsigned long iPhiAngle = 0; iPhiAngle < phiAngleList.size(); iPhiAngle++)
      for (unsigned long iVertex = 0; iVertex < xcoordPhiAngle[iPhiAngle].size(); iVertex++)
        for (unsigned long jVertex = 0; jVertex < xcoordPhiAngle[iPhiAngle].size() - 1 - iVertex; jVertex++)
          if (xcoordPhiAngle[iPhiAngle][jVertex] > xcoordPhiAngle[iPhiAngle][jVertex + 1]) {
            auxXCoord = xcoordPhiAngle[iPhiAngle][jVertex];
            xcoordPhiAngle[iPhiAngle][jVertex] = xcoordPhiAngle[iPhiAngle][jVertex + 1];
            xcoordPhiAngle[iPhiAngle][jVertex + 1] = auxXCoord;
            auxYCoord = ycoordPhiAngle[iPhiAngle][jVertex];
            ycoordPhiAngle[iPhiAngle][jVertex] = ycoordPhiAngle[iPhiAngle][jVertex + 1];
            ycoordPhiAngle[iPhiAngle][jVertex + 1] = auxYCoord;
            auxZCoord = zcoordPhiAngle[iPhiAngle][jVertex];
            zcoordPhiAngle[iPhiAngle][jVertex] = zcoordPhiAngle[iPhiAngle][jVertex + 1];
            zcoordPhiAngle[iPhiAngle][jVertex + 1] = auxZCoord;
            auxPress = pressurePhiAngle[iPhiAngle][jVertex];
            pressurePhiAngle[iPhiAngle][jVertex] = pressurePhiAngle[iPhiAngle][jVertex + 1];
            pressurePhiAngle[iPhiAngle][jVertex + 1] = auxPress;
            auxArea = faceAreaPhiAngle[iPhiAngle][jVertex];
            faceAreaPhiAngle[iPhiAngle][jVertex] = faceAreaPhiAngle[iPhiAngle][jVertex + 1];
            faceAreaPhiAngle[iPhiAngle][jVertex + 1] = auxArea;
            auxPoint = idPointPhiAngle[iPhiAngle][jVertex];
            idPointPhiAngle[iPhiAngle][jVertex] = idPointPhiAngle[iPhiAngle][jVertex + 1];
            idPointPhiAngle[iPhiAngle][jVertex + 1] = auxPoint;
            auxDomain = idDomainPhiAngle[iPhiAngle][jVertex];
            idDomainPhiAngle[iPhiAngle][jVertex] = idDomainPhiAngle[iPhiAngle][jVertex + 1];
            idDomainPhiAngle[iPhiAngle][jVertex + 1] = auxDomain;
          }

    /*--- Check that all the azimuth lists have the same size ---*/

    auto nVertex = xcoordPhiAngle[0].size();
    for (unsigned long iPhiAngle = 0; iPhiAngle < phiAngleList.size(); iPhiAngle++) {
      auto nVertexAux = xcoordPhiAngle[iPhiAngle].size();
      if (nVertexAux != nVertex) cout << "Be careful! One azimuth list is shorter than the other.\n";
      nVertex = min(nVertex, nVertexAux);
    }

    /*--- Compute equivalent area distribution at each azimuth angle ---*/

    for (unsigned long iPhiAngle = 0; iPhiAngle < phiAngleList.size(); iPhiAngle++) {
      equivAreaPhiAngle[iPhiAngle][0] = 0.0;
      for (unsigned long iVertex = 1; iVertex < equivAreaPhiAngle[iPhiAngle].size(); iVertex++) {
        equivAreaPhiAngle[iPhiAngle][iVertex] = 0.0;

        coordI = xcoordPhiAngle[iPhiAngle][iVertex] * cos(aoA) - zcoordPhiAngle[iPhiAngle][iVertex] * sin(aoA);

        for (unsigned long jVertex = 0; jVertex < iVertex - 1; jVertex++) {
          coordJ = xcoordPhiAngle[iPhiAngle][jVertex] * cos(aoA) - zcoordPhiAngle[iPhiAngle][jVertex] * sin(aoA);
          jp1Coord =
              xcoordPhiAngle[iPhiAngle][jVertex + 1] * cos(aoA) - zcoordPhiAngle[iPhiAngle][jVertex + 1] * sin(aoA);

          jFunction = factor * (pressurePhiAngle[iPhiAngle][jVertex] - pressureInf) * sqrt(coordI - coordJ);
          jp1Function = factor * (pressurePhiAngle[iPhiAngle][jVertex + 1] - pressureInf) * sqrt(coordI - jp1Coord);

          deltaX = (jp1Coord - coordJ);
          meanFunction = 0.5 * (jp1Function + jFunction);
          equivAreaPhiAngle[iPhiAngle][iVertex] += deltaX * meanFunction;
        }
      }
    }

    /*--- Create a file with the equivalent area distribution at each azimuthal angle ---*/

    nearFieldEAFile.precision(config->GetOutputPrecision());

    nearFieldEAFile.open("Equivalent_Area.dat", ios::out);
    nearFieldEAFile << "TITLE = \"Equivalent Area evaluation at each azimuthal angle\""
                    << "\n";

    if (config->GetSystemMeasurements() == US)
      nearFieldEAFile << "VARIABLES = \"Height (in) at r=" << rPlane * 12.0 << " in. (cyl. coord. system)\"";
    else
      nearFieldEAFile << "VARIABLES = \"Height (m) at r=" << rPlane << " m. (cylindrical coordinate system)\"";

    for (unsigned long iPhiAngle = 0; iPhiAngle < phiAngleList.size(); iPhiAngle++) {
      if (config->GetSystemMeasurements() == US)
        nearFieldEAFile << ", \"Equivalent Area (ft<sup>2</sup>), <greek>F</greek>= " << phiAngleList[iPhiAngle]
                        << " deg.\"";
      else
        nearFieldEAFile << ", \"Equivalent Area (m<sup>2</sup>), <greek>F</greek>= " << phiAngleList[iPhiAngle]
                        << " deg.\"";
    }

    nearFieldEAFile << "\n";
    for (unsigned long iVertex = 0; iVertex < equivAreaPhiAngle[0].size(); iVertex++) {
      su2double xcoordRot = xcoordPhiAngle[0][iVertex] * cos(aoA) - zcoordPhiAngle[0][iVertex] * sin(aoA);
      su2double xcoordRotInit = xcoordPhiAngle[0][0] * cos(aoA) - zcoordPhiAngle[0][0] * sin(aoA);

      if (config->GetSystemMeasurements() == US)
        nearFieldEAFile << scientific << (xcoordRot - xcoordRotInit) * 12.0;
      else
        nearFieldEAFile << scientific << (xcoordRot - xcoordRotInit);

      for (unsigned long iPhiAngle = 0; iPhiAngle < phiAngleList.size(); iPhiAngle++) {
        nearFieldEAFile << scientific << ", " << equivAreaPhiAngle[iPhiAngle][iVertex];
      }

      nearFieldEAFile << "\n";
    }
    nearFieldEAFile.close();

    /*--- Read target equivalent area from the configuration file,
     this first implementation requires a complete table (same as the original
     EA table). so... no interpolation. ---*/

    vector<vector<su2double> > targetAreaPhiAngleTrans;
    targetEAFile.open("TargetEA.dat", ios::in);

    if (targetEAFile.fail()) {
      /*--- Set the table to 0 ---*/
      for (unsigned long iPhiAngle = 0; iPhiAngle < phiAngleList.size(); iPhiAngle++)
        for (unsigned long iVertex = 0; iVertex < targetAreaPhiAngle[iPhiAngle].size(); iVertex++)
          targetAreaPhiAngle[iPhiAngle][iVertex] = 0.0;
    } else {
      /*--- skip header lines ---*/

      string line;
      getline(targetEAFile, line);
      getline(targetEAFile, line);

      while (targetEAFile) {
        string line;
        getline(targetEAFile, line);
        istringstream is(line);
        vector<su2double> row;
        unsigned short iter = 0;

        while (is.good()) {
          string token;
          getline(is, token, ',');

          istringstream js(token);

          su2double data;
          js >> data;

          /*--- The first element in the table is the coordinate (in or m)---*/

          if (iter != 0) row.push_back(data);
          iter++;
        }
        targetAreaPhiAngleTrans.push_back(row);
      }

      for (unsigned long iPhiAngle = 0; iPhiAngle < phiAngleList.size(); iPhiAngle++)
        for (unsigned long iVertex = 0; iVertex < equivAreaPhiAngle[iPhiAngle].size(); iVertex++)
          targetAreaPhiAngle[iPhiAngle][iVertex] = targetAreaPhiAngleTrans[iVertex][iPhiAngle];
    }

    /*--- Divide by the number of Phi angles in the nearfield ---*/

    su2double phiFactor = 1.0 / su2double(phiAngleList.size());

    /*--- Evaluate the objective function ---*/

    inverseDesign = 0;
    for (unsigned long iPhiAngle = 0; iPhiAngle < phiAngleList.size(); iPhiAngle++)
      for (unsigned long iVertex = 0; iVertex < equivAreaPhiAngle[iPhiAngle].size(); iVertex++) {
        weightPhiAngle[iPhiAngle][iVertex] = 1.0;
        coordI = xcoordPhiAngle[iPhiAngle][iVertex];

        su2double difference = equivAreaPhiAngle[iPhiAngle][iVertex] - targetAreaPhiAngle[iPhiAngle][iVertex];
        su2double percentage = fabs(difference) * 100 / fabs(targetAreaPhiAngle[iPhiAngle][iVertex]);

        if ((percentage < 0.1) || (coordI < xCoordBeginOF) || (coordI > xCoordEndOF)) difference = 0.0;

        inverseDesign += eaScaleFactor * phiFactor * weightPhiAngle[iPhiAngle][iVertex] * difference * difference;
      }

    /*--- Evaluate the weight of the nearfield pressure (adjoint input) ---*/

    for (unsigned long iPhiAngle = 0; iPhiAngle < phiAngleList.size(); iPhiAngle++) {
      for (unsigned long iVertex = 0; iVertex < equivAreaPhiAngle[iPhiAngle].size(); iVertex++) {
        coordI = xcoordPhiAngle[iPhiAngle][iVertex];
        nearFieldWeightPhiAngle[iPhiAngle][iVertex] = 0.0;
        for (unsigned long jVertex = iVertex; jVertex < equivAreaPhiAngle[iPhiAngle].size(); jVertex++) {
          coordJ = xcoordPhiAngle[iPhiAngle][jVertex];
          weightPhiAngle[iPhiAngle][iVertex] = 1.0;

          su2double difference = equivAreaPhiAngle[iPhiAngle][jVertex] - targetAreaPhiAngle[iPhiAngle][jVertex];
          su2double percentage = fabs(difference) * 100 / fabs(targetAreaPhiAngle[iPhiAngle][jVertex]);

          if ((percentage < 0.1) || (coordJ < xCoordBeginOF) || (coordJ > xCoordEndOF)) difference = 0.0;

          nearFieldWeightPhiAngle[iPhiAngle][iVertex] += eaScaleFactor * phiFactor *
                                                         weightPhiAngle[iPhiAngle][iVertex] * 2.0 * difference *
                                                         factor * sqrt(coordJ - coordI);
        }
      }
    }

    /*--- Write the Nearfield pressure at each Azimuthal PhiAngle ---*/

    equivAreaFile.precision(config->GetOutputPrecision());

    equivAreaFile.open("nearfield_flow.dat", ios::out);
    equivAreaFile << "TITLE = \"Equivalent Area evaluation at each azimuthal angle\""
                  << "\n";

    if (config->GetSystemMeasurements() == US)
      equivAreaFile << "VARIABLES = \"Height (in) at r=" << rPlane * 12.0
                    << " in. (cyl. coord. system)\",\"Equivalent Area (ft<sup>2</sup>)\",\"Target Equivalent Area "
                       "(ft<sup>2</sup>)\",\"Cp\""
                    << "\n";
    else
      equivAreaFile << "VARIABLES = \"Height (m) at r=" << rPlane
                    << " m. (cylindrical coordinate system)\",\"Equivalent Area (m<sup>2</sup>)\",\"Target Equivalent "
                       "Area (m<sup>2</sup>)\",\"Cp\""
                    << "\n";

    for (unsigned long iPhiAngle = 0; iPhiAngle < phiAngleList.size(); iPhiAngle++) {
      equivAreaFile << fixed << "ZONE T= \"<greek>F</greek>=" << phiAngleList[iPhiAngle] << " deg.\""
                    << "\n";
      for (unsigned long iVertex = 0; iVertex < xcoordPhiAngle[iPhiAngle].size(); iVertex++) {
        su2double xcoordRot = xcoordPhiAngle[0][iVertex] * cos(aoA) - zcoordPhiAngle[0][iVertex] * sin(aoA);
        su2double xcoordRotInit = xcoordPhiAngle[0][0] * cos(aoA) - zcoordPhiAngle[0][0] * sin(aoA);

        if (config->GetSystemMeasurements() == US)
          equivAreaFile << scientific << (xcoordRot - xcoordRotInit) * 12.0;
        else
          equivAreaFile << scientific << (xcoordRot - xcoordRotInit);

        equivAreaFile << scientific << ", " << equivAreaPhiAngle[iPhiAngle][iVertex] << ", "
                      << targetAreaPhiAngle[iPhiAngle][iVertex] << ", "
                      << (pressurePhiAngle[iPhiAngle][iVertex] - pressureInf) / pressureInf << "\n";
      }
    }

    equivAreaFile.close();
  }

  /*--- Send the value of the NearField coefficient to all the processors ---*/

  SU2_MPI::Bcast(&inverseDesign, 1, MPI_DOUBLE, MASTER_NODE, SU2_MPI::GetComm());

  /*--- Store the value of the NearField coefficient ---*/

  solver->SetTotalCEquivArea(inverseDesign);
  SetHistoryOutputValue("EQUIVALENT_AREA", inverseDesign);
}

void CFlowOutput::WriteAdditionalFiles(CConfig* config, CGeometry* geometry, CSolver** solverContainer) {
  if (config->GetFixedCLMode() || (config->GetKindStreamwisePeriodic() == EnumStreamwisePeriodic::MASSFLOW)) {
    WriteMetaData(config);
  }

  if (config->GetWrtForcesBreakdown()) {
    WriteForcesBreakdown(config, solverContainer[FLOW_SOL]);
  }
}

void CFlowOutput::WriteMetaData(const CConfig* config) {
  ofstream metaFile;

  string filename = "flow";

  filename = config->GetFilename(filename, ".meta", curTimeIter);

  /*--- All processors open the file. ---*/

  if (rank == MASTER_NODE) {
    cout << "Writing Flow Meta-Data file: " << filename << endl;

    metaFile.open(filename.c_str(), ios::out);
    metaFile.precision(15);

    if (config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST ||
        config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND)
      metaFile << "ITER= " << curTimeIter + 1 << endl;
    else
      metaFile << "ITER= " << curInnerIter + config->GetExtIterOffSet() + 1 << endl;

    if (config->GetFixedCLMode()) {
      metaFile << "AOA= " << config->GetAoA() - config->GetAoAOffset() << endl;
      metaFile << "SIDESLIP_ANGLE= " << config->GetAoS() - config->GetAoSOffset() << endl;
      metaFile << "DCD_DCL_VALUE= " << config->GetdCDDCL() << endl;
      if (nDim == 3) {
        metaFile << "DCMX_DCL_VALUE= " << config->GetdCMxDCL() << endl;
        metaFile << "DCMY_DCL_VALUE= " << config->GetdCMyDCL() << endl;
      }
      metaFile << "DCMZ_DCL_VALUE= " << config->GetdCMzDCL() << endl;
    }
    metaFile << "INITIAL_BCTHRUST= " << config->GetInitialBCThrust() << endl;

    if ((config->GetKindSolver() == MainSolver::DISC_ADJ_EULER ||
         config->GetKindSolver() == MainSolver::DISC_ADJ_NAVIER_STOKES ||
         config->GetKindSolver() == MainSolver::DISC_ADJ_RANS)) {
      metaFile << "SENS_AOA=" << GetHistoryFieldValue("SENS_AOA") * PI_NUMBER / 180.0 << endl;
    }

    if (config->GetKindStreamwisePeriodic() == EnumStreamwisePeriodic::MASSFLOW) {
      metaFile << "STREAMWISE_PERIODIC_PRESSURE_DROP=" << GetHistoryFieldValue("STREAMWISE_DP") << endl;
    }
  }

  metaFile.close();
}

void CFlowOutput::WriteForcesBreakdown(const CConfig* config, const CSolver* flowSolver) const {
  // clang-format off
  if (rank != MASTER_NODE) return;

  const bool compressible = (config->GetKindRegime() == EnumRegime::COMPRESSIBLE);
  const bool incompressible = (config->GetKindRegime() == EnumRegime::INCOMPRESSIBLE);
  const bool unsteady = config->GetTimeDomain();
  const bool viscous = config->GetViscous();
  const bool dynamicGrid = config->GetDynamicGrid();
  const bool gravity = config->GetGravityForce();
  const TurbModel kindTurbModel = config->GetKindTurbModel();
  const bool turbulent = kindTurbModel != TurbModel::NONE;
  const TurbTransModel kindTransModel = config->GetKindTransModel();
  const bool transition = kindTransModel != TurbTransModel::NONE;
  const bool fixedCl = config->GetFixedCLMode();
  const auto kindSolver = config->GetKindSolver();
  const auto refNonDim = config->GetRefNonDim();
  const auto nMonitoring = config->GetnMarkerMonitoring();

  string fileName = config->GetBreakdownFileName();
  fileName = config->GetFilename(fileName, ".dat", config->GetTimeIter());


  /*--- Output the mean flow solution using only the master node ---*/

  cout << "\nWriting the forces breakdown file (" << fileName << ")." << endl;

  vector<su2double> surfaceCL(nMonitoring);
  vector<su2double> surfaceCD(nMonitoring);
  vector<su2double> surfaceCSF(nMonitoring);
  vector<su2double> surfaceCEff(nMonitoring);
  vector<su2double> surfaceCFx(nMonitoring);
  vector<su2double> surfaceCFy(nMonitoring);
  vector<su2double> surfaceCFz(nMonitoring);
  vector<su2double> surfaceCMx(nMonitoring);
  vector<su2double> surfaceCMy(nMonitoring);
  vector<su2double> surfaceCMz(nMonitoring);

  vector<su2double> surfaceCLInv(nMonitoring);
  vector<su2double> surfaceCDInv(nMonitoring);
  vector<su2double> surfaceCSFInv(nMonitoring);
  vector<su2double> surfaceCEffInv(nMonitoring);
  vector<su2double> surfaceCFxInv(nMonitoring);
  vector<su2double> surfaceCFyInv(nMonitoring);
  vector<su2double> surfaceCFzInv(nMonitoring);
  vector<su2double> surfaceCMxInv(nMonitoring);
  vector<su2double> surfaceCMyInv(nMonitoring);
  vector<su2double> surfaceCMzInv(nMonitoring);

  vector<su2double> surfaceCLVisc(nMonitoring);
  vector<su2double> surfaceCDVisc(nMonitoring);
  vector<su2double> surfaceCSFVisc(nMonitoring);
  vector<su2double> surfaceCEffVisc(nMonitoring);
  vector<su2double> surfaceCFxVisc(nMonitoring);
  vector<su2double> surfaceCFyVisc(nMonitoring);
  vector<su2double> surfaceCFzVisc(nMonitoring);
  vector<su2double> surfaceCMxVisc(nMonitoring);
  vector<su2double> surfaceCMyVisc(nMonitoring);
  vector<su2double> surfaceCMzVisc(nMonitoring);

  vector<su2double> surfaceCLMnt(nMonitoring);
  vector<su2double> surfaceCDMnt(nMonitoring);
  vector<su2double> surfaceCSFMnt(nMonitoring);
  vector<su2double> surfaceCEffMnt(nMonitoring);
  vector<su2double> surfaceCFxMnt(nMonitoring);
  vector<su2double> surfaceCFyMnt(nMonitoring);
  vector<su2double> surfaceCFzMnt(nMonitoring);
  vector<su2double> surfaceCMxMnt(nMonitoring);
  vector<su2double> surfaceCMyMnt(nMonitoring);
  vector<su2double> surfaceCMzMnt(nMonitoring);

  /*--- Flow solution coefficients ---*/

  const auto totalCL = flowSolver->GetTotalCL();
  const auto totalCD = flowSolver->GetTotalCD();
  const auto totalCSF = flowSolver->GetTotalCSF();
  const auto totalCEff = flowSolver->GetTotalCEff();
  const auto totalCMx = flowSolver->GetTotalCMx();
  const auto totalCMy = flowSolver->GetTotalCMy();
  const auto totalCMz = flowSolver->GetTotalCMz();
  const auto totalCFx = flowSolver->GetTotalCFx();
  const auto totalCFy = flowSolver->GetTotalCFy();
  const auto totalCFz = flowSolver->GetTotalCFz();

  su2double totalCoPx = 0.0, totalCoPy = 0.0, totalCoPz = 0.0;
  if (nDim == 2) {
    totalCoPx = flowSolver->GetTotalCoPx() / flowSolver->GetTotalCFy();
    totalCoPy = flowSolver->GetTotalCoPy() / flowSolver->GetTotalCFx();
  } else {
    totalCoPx = flowSolver->GetTotalCoPx() / flowSolver->GetTotalCFz();
    totalCoPz = flowSolver->GetTotalCoPz() / flowSolver->GetTotalCFx();
  }
  if (usUnits) {
    totalCoPx *= 12.0;
    totalCoPy *= 12.0;
    totalCoPz *= 12.0;
  }

  /*--- Flow inviscid solution coefficients ---*/

  const auto invCL = flowSolver->GetAllBoundCLInv();
  const auto invCD = flowSolver->GetAllBoundCDInv();
  const auto invCSF = flowSolver->GetAllBoundCSFInv();
  const auto invCEff = flowSolver->GetAllBoundCEffInv();
  const auto invCMx = flowSolver->GetAllBoundCMxInv();
  const auto invCMy = flowSolver->GetAllBoundCMyInv();
  const auto invCMz = flowSolver->GetAllBoundCMzInv();
  const auto invCFx = flowSolver->GetAllBoundCFxInv();
  const auto invCFy = flowSolver->GetAllBoundCFyInv();
  const auto invCFz = flowSolver->GetAllBoundCFzInv();

  /*--- Flow viscous solution coefficients ---*/

  const auto viscCL = flowSolver->GetAllBoundCLVisc();
  const auto viscCD = flowSolver->GetAllBoundCDVisc();
  const auto viscCSF = flowSolver->GetAllBoundCSFVisc();
  const auto viscCEff = flowSolver->GetAllBoundCEffVisc();
  const auto viscCMx = flowSolver->GetAllBoundCMxVisc();
  const auto viscCMy = flowSolver->GetAllBoundCMyVisc();
  const auto viscCMz = flowSolver->GetAllBoundCMzVisc();
  const auto viscCFx = flowSolver->GetAllBoundCFxVisc();
  const auto viscCFy = flowSolver->GetAllBoundCFyVisc();
  const auto viscCFz = flowSolver->GetAllBoundCFzVisc();

  /*--- Flow momentum solution coefficients ---*/

  const auto mntCL = flowSolver->GetAllBoundCLMnt();
  const auto mntCD = flowSolver->GetAllBoundCDMnt();
  const auto mntCSF = flowSolver->GetAllBoundCSFMnt();
  const auto mntCEff = flowSolver->GetAllBoundCEffMnt();
  const auto mntCMx = flowSolver->GetAllBoundCMxMnt();
  const auto mntCMy = flowSolver->GetAllBoundCMyMnt();
  const auto mntCMz = flowSolver->GetAllBoundCMzMnt();
  const auto mntCFx = flowSolver->GetAllBoundCFxMnt();
  const auto mntCFy = flowSolver->GetAllBoundCFyMnt();
  const auto mntCFz = flowSolver->GetAllBoundCFzMnt();

  /*--- Look over the markers being monitored and get the desired values ---*/

  for (auto iMarker = 0u; iMarker < nMonitoring; iMarker++) {
    surfaceCL[iMarker] = flowSolver->GetSurfaceCL(iMarker);
    surfaceCD[iMarker] = flowSolver->GetSurfaceCD(iMarker);
    surfaceCSF[iMarker] = flowSolver->GetSurfaceCSF(iMarker);
    surfaceCEff[iMarker] = flowSolver->GetSurfaceCEff(iMarker);
    surfaceCMx[iMarker] = flowSolver->GetSurfaceCMx(iMarker);
    surfaceCMy[iMarker] = flowSolver->GetSurfaceCMy(iMarker);
    surfaceCMz[iMarker] = flowSolver->GetSurfaceCMz(iMarker);
    surfaceCFx[iMarker] = flowSolver->GetSurfaceCFx(iMarker);
    surfaceCFy[iMarker] = flowSolver->GetSurfaceCFy(iMarker);
    surfaceCFz[iMarker] = flowSolver->GetSurfaceCFz(iMarker);

    surfaceCLInv[iMarker] = flowSolver->GetSurfaceCLInv(iMarker);
    surfaceCDInv[iMarker] = flowSolver->GetSurfaceCDInv(iMarker);
    surfaceCSFInv[iMarker] = flowSolver->GetSurfaceCSFInv(iMarker);
    surfaceCEffInv[iMarker] = flowSolver->GetSurfaceCEffInv(iMarker);
    surfaceCMxInv[iMarker] = flowSolver->GetSurfaceCMxInv(iMarker);
    surfaceCMyInv[iMarker] = flowSolver->GetSurfaceCMyInv(iMarker);
    surfaceCMzInv[iMarker] = flowSolver->GetSurfaceCMzInv(iMarker);
    surfaceCFxInv[iMarker] = flowSolver->GetSurfaceCFxInv(iMarker);
    surfaceCFyInv[iMarker] = flowSolver->GetSurfaceCFyInv(iMarker);
    surfaceCFzInv[iMarker] = flowSolver->GetSurfaceCFzInv(iMarker);
    surfaceCLVisc[iMarker] = flowSolver->GetSurfaceCLVisc(iMarker);
    surfaceCDVisc[iMarker] = flowSolver->GetSurfaceCDVisc(iMarker);
    surfaceCSFVisc[iMarker] = flowSolver->GetSurfaceCSFVisc(iMarker);
    surfaceCEffVisc[iMarker] = flowSolver->GetSurfaceCEffVisc(iMarker);
    surfaceCMxVisc[iMarker] = flowSolver->GetSurfaceCMxVisc(iMarker);
    surfaceCMyVisc[iMarker] = flowSolver->GetSurfaceCMyVisc(iMarker);
    surfaceCMzVisc[iMarker] = flowSolver->GetSurfaceCMzVisc(iMarker);
    surfaceCFxVisc[iMarker] = flowSolver->GetSurfaceCFxVisc(iMarker);
    surfaceCFyVisc[iMarker] = flowSolver->GetSurfaceCFyVisc(iMarker);
    surfaceCFzVisc[iMarker] = flowSolver->GetSurfaceCFzVisc(iMarker);

    surfaceCLMnt[iMarker] = flowSolver->GetSurfaceCLMnt(iMarker);
    surfaceCDMnt[iMarker] = flowSolver->GetSurfaceCDMnt(iMarker);
    surfaceCSFMnt[iMarker] = flowSolver->GetSurfaceCSFMnt(iMarker);
    surfaceCEffMnt[iMarker] = flowSolver->GetSurfaceCEffMnt(iMarker);
    surfaceCMxMnt[iMarker] = flowSolver->GetSurfaceCMxMnt(iMarker);
    surfaceCMyMnt[iMarker] = flowSolver->GetSurfaceCMyMnt(iMarker);
    surfaceCMzMnt[iMarker] = flowSolver->GetSurfaceCMzMnt(iMarker);
    surfaceCFxMnt[iMarker] = flowSolver->GetSurfaceCFxMnt(iMarker);
    surfaceCFyMnt[iMarker] = flowSolver->GetSurfaceCFyMnt(iMarker);
    surfaceCFzMnt[iMarker] = flowSolver->GetSurfaceCFzMnt(iMarker);
  }

  /*--- Write file name with extension ---*/

  ofstream file;
  file.open(fileName);

  file << "\n";
  file << "-------------------------------------------------------------------------\n";
  file << "|    ___ _   _ ___                                                      |\n";
  file << "|   / __| | | |_  )   Release 8.5.0 \"Harrier\"                           |\n";
  file << "|   \\__ \\ |_| |/ /                                                      |\n";
  file << "|   |___/\\___//___|   Suite (Computational Fluid Dynamics Code)         |\n";
  file << "|                                                                       |\n";
  file << "-------------------------------------------------------------------------\n";
  file << "| SU2 Project Website: https://su2code.github.io                        |\n";
  file << "|                                                                       |\n";
  file << "| The SU2 Project is maintained by the SU2 Foundation                   |\n";
  file << "| (http://su2foundation.org)                                            |\n";
  file << "-------------------------------------------------------------------------\n";
  file << "| Copyright 2012-2026, SU2 Contributors                                 |\n";
  file << "|                                                                       |\n";
  file << "| SU2 is free software; you can redistribute it and/or                  |\n";
  file << "| modify it under the terms of the GNU Lesser General Public            |\n";
  file << "| License as published by the Free Software Foundation; either          |\n";
  file << "| version 2.1 of the License, or (at your option) any later version.    |\n";
  file << "|                                                                       |\n";
  file << "| SU2 is distributed in the hope that it will be useful,                |\n";
  file << "| but WITHOUT ANY WARRANTY; without even the implied warranty of        |\n";
  file << "| MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU      |\n";
  file << "| Lesser General Public License for more details.                       |\n";
  file << "|                                                                       |\n";
  file << "| You should have received a copy of the GNU Lesser General Public      |\n";
  file << "| License along with SU2. If not, see <http://www.gnu.org/licenses/>.   |\n";
  file << "-------------------------------------------------------------------------\n";

  file.precision(6);

  file << "\n\nProblem definition:\n\n";

  switch (kindSolver) {
    case MainSolver::EULER:
    case MainSolver::INC_EULER:
      if (compressible) file << "Compressible Euler equations.\n";
      if (incompressible) file << "Incompressible Euler equations.\n";
      break;
    case MainSolver::NAVIER_STOKES:
    case MainSolver::INC_NAVIER_STOKES:
      if (compressible) file << "Compressible Laminar Navier-Stokes' equations.\n";
      if (incompressible) file << "Incompressible Laminar Navier-Stokes' equations.\n";
      break;
    case MainSolver::RANS:
    case MainSolver::INC_RANS:
      if (compressible) file << "Compressible RANS equations.\n";
      if (incompressible) file << "Incompressible RANS equations.\n";
      file << "Turbulence model: ";
      switch (kindTurbModel) {
        case TurbModel::NONE: break;
        case TurbModel::SA:
          /// TODO: add the submodels here
          file << "Spalart Allmaras\n";
          break;
        case TurbModel::SST:
          /// TODO: add the submodels here
          if (config->GetSSTParsedOptions().sust)
            file << "Menter's SST with sustaining terms\n";
          else
            file << "Menter's SST\n";
         break;
      }
      if (transition) {
        file << "Transition model: ";
        switch (kindTransModel) {
        case TurbTransModel::NONE: break;
        case TurbTransModel::LM:
          file << "Langtry and Menter's transition";
          if (config->GetLMParsedOptions().lm2015) {
            file << " w/ cross-flow corrections (2015)\n";
          } else {
            file << " (2009)\n";
          }
          break;
        }
      }
      break;
    default:
      break;
  }

  /*--- Compressible version of console output ---*/

  if (compressible) {
    file << "Mach number: " << config->GetMach() << ".\n";
    file << "Angle of attack (AoA): " << config->GetAoA() << " deg, and angle of sideslip (AoS): " << config->GetAoS()
         << " deg.\n";
    if (viscous)
      file << "Reynolds number: " << config->GetReynolds() << ".\n";

    if (fixedCl) {
      file << "Simulation at a cte. CL: " << config->GetTargetCL() << ".\n";
      file << "Approx. Delta CL / Delta AoA: " << config->GetdCLDAlpha() << " (1/deg).\n";
      file << "Approx. Delta CD / Delta CL: " << config->GetdCDDCL() << ".\n";
      if (nDim == 3) {
        file << "Approx. Delta CMx / Delta CL: " << config->GetdCMxDCL() << ".\n";
        file << "Approx. Delta CMy / Delta CL: " << config->GetdCMyDCL() << ".\n";
      }
      file << "Approx. Delta CMz / Delta CL: " << config->GetdCMzDCL() << ".\n";
    }

    if (refNonDim == DIMENSIONAL) {
      file << "Dimensional simulation.\n";
    } else if (refNonDim == FREESTREAM_PRESS_EQ_ONE) {
      file << "Non-Dimensional simulation (P=1.0, Rho=1.0, T=1.0 at the farfield).\n";
    } else if (refNonDim == FREESTREAM_VEL_EQ_MACH) {
      file << "Non-Dimensional simulation (V=Mach, Rho=1.0, T=1.0 at the farfield).\n";
    } else if (refNonDim == FREESTREAM_VEL_EQ_ONE) {
      file << "Non-Dimensional simulation (V=1.0, Rho=1.0, T=1.0 at the farfield).\n";
    }

    if (siUnits) {
      file << "The reference area is " << config->GetRefArea() << " m^2.\n";
      file << "The reference length is " << config->GetRefLength() << " m.\n";
    }

    if (usUnits) {
      file << "The reference area is " << config->GetRefArea() * 12.0 * 12.0 << " in^2.\n";
      file << "The reference length is " << config->GetRefLength() * 12.0 << " in.\n";
    }
    file << "\n\nProblem definition:\n\n";

    if (viscous) {
      file << "Viscous flow: Computing pressure using the ideal gas law\n";
      file << "based on the free-stream temperature and a density computed\n";
      file << "from the Reynolds number.\n";
    } else {
      file << "Inviscid flow: Computing density based on free-stream\n";
      file << "temperature and pressure using the ideal gas law.\n";
    }

    if (dynamicGrid)
      file << "Force coefficients computed using MACH_MOTION.\n";
    else
      file << "Force coefficients computed using free-stream values.\n";

    file << "-- Input conditions:\n";

    switch (config->GetKindFluidModel()) {
      case STANDARD_AIR:
        file << "Fluid Model: STANDARD_AIR \n";
        file << "Specific gas constant: " << config->GetGasConstant();
        if (siUnits) file << " N.m/kg.K.\n";
        else file << " lbf.ft/slug.R.\n";
        file << "Specific gas constant (non-dim): " << config->GetGasConstantND() << "\n";
        file << "Specific Heat Ratio: 1.4000 \n";
        break;

      case IDEAL_GAS:
        file << "Fluid Model: IDEAL_GAS \n";
        file << "Specific gas constant: " << config->GetGasConstant() << " N.m/kg.K.\n";
        file << "Specific gas constant (non-dim): " << config->GetGasConstantND() << "\n";
        file << "Specific Heat Ratio: " << config->GetGamma() << "\n";
        break;

      case VW_GAS:
        file << "Fluid Model: Van der Waals \n";
        file << "Specific gas constant: " << config->GetGasConstant() << " N.m/kg.K.\n";
        file << "Specific gas constant (non-dim): " << config->GetGasConstantND() << "\n";
        file << "Specific Heat Ratio: " << config->GetGamma() << "\n";
        file << "Critical Pressure:   " << config->GetPressureCritical() << " Pa.\n";
        file << "Critical Temperature:  " << config->GetTemperatureCritical() << " K.\n";
        file << "Critical Pressure (non-dim):   " << config->GetPressureCritical() / config->GetPressureRef()
             << "\n";
        file << "Critical Temperature (non-dim) :  "
             << config->GetTemperatureCritical() / config->GetTemperatureRef() << "\n";
        break;

      case PR_GAS:
        file << "Fluid Model: Peng-Robinson \n";
        file << "Specific gas constant: " << config->GetGasConstant() << " N.m/kg.K.\n";
        file << "Specific gas constant(non-dim): " << config->GetGasConstantND() << "\n";
        file << "Specific Heat Ratio: " << config->GetGamma() << "\n";
        file << "Critical Pressure:   " << config->GetPressureCritical() << " Pa.\n";
        file << "Critical Temperature:  " << config->GetTemperatureCritical() << " K.\n";
        file << "Critical Pressure (non-dim):   " << config->GetPressureCritical() / config->GetPressureRef()
             << "\n";
        file << "Critical Temperature (non-dim) :  "
             << config->GetTemperatureCritical() / config->GetTemperatureRef() << "\n";
        break;

     case FLUID_FLAMELET:
        file << "Fluid Model: FLAMELET \n";
        break;

      case COOLPROP: {
        CCoolProp auxFluidModel(config->GetFluidName());
        file << "Fluid Model: CoolProp library \n";
        file << "Specific gas constant: " << auxFluidModel.GetGasConstant()<< " N.m/kg.K.\n";
        file << "Specific gas constant(non-dim): " << config->GetGasConstantND() << "\n";
        file << "Specific Heat Ratio: "<< auxFluidModel.GetGamma() << "\n";
        file << "Critical Pressure:   " << auxFluidModel.GetPressureCritical() << " Pa.\n";
        file << "Critical Temperature:  " << auxFluidModel.GetTemperatureCritical()<< " K.\n";
        file << "Critical Pressure (non-dim):   " << auxFluidModel.GetPressureCritical()/ config->GetPressureRef()
            << "\n";
        file << "Critical Temperature (non-dim) :  "
            << auxFluidModel.GetTemperatureCritical() / config->GetTemperatureRef() << "\n";
        } break;
    }

    if (viscous) {
      switch (config->GetKindViscosityModel()) {
        case VISCOSITYMODEL::CONSTANT:
          file << "Viscosity Model: CONSTANT_VISCOSITY  \n";
          file << "Laminar Viscosity: " << config->GetMuConstant();
          if (siUnits) file << " N.s/m^2.\n";
          else file << " lbf.s/ft^2.\n";
          file << "Laminar Viscosity (non-dim): " << config->GetMuConstantND() << "\n";
          break;

        case VISCOSITYMODEL::COOLPROP:
          file << "Viscosity Model: CoolProp  \n";
          break;

        case VISCOSITYMODEL::SUTHERLAND:
          file << "Viscosity Model: SUTHERLAND \n";
          file << "Ref. Laminar Viscosity: " << config->GetMuRef();
          if (siUnits) file << " N.s/m^2.\n";
          else file << " lbf.s/ft^2.\n";
          file << "Ref. Temperature: " << config->GetMuTemperatureRef();
          if (siUnits) file << " K.\n";
          else file << " R.\n";
          file << "Sutherland Constant: " << config->GetMuS();
          if (siUnits) file << " K.\n";
          else file << " R.\n";
          file << "Laminar Viscosity (non-dim): " << config->GetMuConstantND() << "\n";
          file << "Ref. Temperature (non-dim): " << config->GetMuTemperatureRefND() << "\n";
          file << "Sutherland constant (non-dim): " << config->GetMuSND() << "\n";
          break;

        default:
          break;
      }
      switch (config->GetKindConductivityModel()) {
        case CONDUCTIVITYMODEL::CONSTANT_PRANDTL:
          file << "Conductivity Model: CONSTANT_PRANDTL \n";
          file << "Prandtl: " << config->GetPrandtlLam() << "\n";
          break;

        case CONDUCTIVITYMODEL::CONSTANT:
          file << "Conductivity Model: CONSTANT \n";
          file << "Molecular Conductivity: " << config->GetThermalConductivityConstant() << " W/m^2.K.\n";
          file << "Molecular Conductivity (non-dim): " << config->GetThermalConductivityConstantND() << "\n";
          break;
        case CONDUCTIVITYMODEL::COOLPROP:
          file << "Conductivity Model: COOLPROP \n";
          break;
        default:
          break;
      }

      if (turbulent) {
        switch (config->GetKindConductivityModelTurb()) {
          case ConductivitymodelTurb::CONSTANT_PRANDTL:
            file << "Turbulent Conductivity Model: CONSTANT_PRANDTL \n";
            file << "Turbulent Prandtl: " << config->GetPrandtlTurb() << "\n";
            break;
          case ConductivitymodelTurb::NONE:
            file << "Turbulent Conductivity Model: NONE \n";
            file << "No turbulent component in effective thermal conductivity.\n";
            break;
        }
      }
    }

    file << "Free-stream static pressure: " << config->GetPressureFreeStream();
    if (siUnits) file << " Pa.\n";
    else file << " psf.\n";

    file << "Free-stream total pressure: "
         << config->GetPressureFreeStream() *
                pow(1.0 + config->GetMach() * config->GetMach() * 0.5 * (config->GetGamma() - 1.0),
                    config->GetGamma() / (config->GetGamma() - 1.0));
    if (siUnits) file << " Pa.\n";
    else file << " psf.\n";

    file << "Free-stream temperature: " << config->GetTemperatureFreeStream();
    if (siUnits) file << " K.\n";
    else file << " R.\n";

    file << "Free-stream total temperature: "
         << config->GetTemperatureFreeStream() *
                (1.0 + config->GetMach() * config->GetMach() * 0.5 * (config->GetGamma() - 1.0));
    if (siUnits) file << " K.\n";
    else file << " R.\n";

    file << "Free-stream density: " << config->GetDensityFreeStream();
    if (siUnits) file << " kg/m^3.\n";
    else file << " slug/ft^3.\n";

    file << "Free-stream velocity: (" << config->GetVelocityFreeStream()[0];
    file << ", " << config->GetVelocityFreeStream()[1];
    if (nDim == 3) {
      file << ", " << config->GetVelocityFreeStream()[2];
    }
    if (siUnits) file << ") m/s. ";
    else file << ") ft/s. ";

    file << "Magnitude: " << config->GetModVelFreeStream();
    if (siUnits) file << " m/s.\n";
    else file << " ft/s.\n";

    file << "Free-stream total energy per unit mass: " << config->GetEnergyFreeStream();
    if (siUnits) file << " m^2/s^2.\n";
    else file << " ft^2/s^2.\n";

    if (viscous) {
      file << "Free-stream viscosity: " << config->GetViscosityFreeStream();
      if (siUnits) file << " N.s/m^2.\n";
      else file << " lbf.s/ft^2.\n";
      if (turbulent) {
        file << "Free-stream turb. kinetic energy per unit mass: " << config->GetTkeFreeStream();
        if (siUnits) file << " m^2/s^2.\n";
        else file << " ft^2/s^2.\n";
        file << "Free-stream specific dissipation: " << config->GetOmegaFreeStream();
        if (siUnits) file << " 1/s.\n";
        else file << " 1/s.\n";
      }
    }

    if (unsteady) {
      file << "Total time: " << config->GetTotalUnstTime() << " s. Time step: " << config->GetDeltaUnstTime()
           << " s.\n";
    }

    /*--- Print out reference values. ---*/

    file << "-- Reference values:\n";

    file << "Reference specific gas constant: " << config->GetGasConstantRef();
    if (siUnits) file << " N.m/kg.K.\n";
    else file << " lbf.ft/slug.R.\n";

    file << "Reference pressure: " << config->GetPressureRef();
    if (siUnits) file << " Pa.\n";
    else file << " psf.\n";

    file << "Reference temperature: " << config->GetTemperatureRef();
    if (siUnits) file << " K.\n";
    else file << " R.\n";

    file << "Reference density: " << config->GetDensityRef();
    if (siUnits) file << " kg/m^3.\n";
    else file << " slug/ft^3.\n";

    file << "Reference velocity: " << config->GetVelocityRef();
    if (siUnits) file << " m/s.\n";
    else file << " ft/s.\n";

    file << "Reference energy per unit mass: " << config->GetEnergyRef();
    if (siUnits) file << " m^2/s^2.\n";
    else file << " ft^2/s^2.\n";

    if (viscous) {
      file << "Reference viscosity: " << config->GetViscosityRef();
      if (siUnits) file << " N.s/m^2.\n";
      else file << " lbf.s/ft^2.\n";
      file << "Reference conductivity: " << config->GetThermalConductivityRef();
      if (siUnits) file << " W/m^2.K.\n";
      else file << " lbf/ft.s.R.\n";
    }

    if (unsteady) file << "Reference time: " << config->GetTimeRef() << " s.\n";

    /*--- Print out resulting non-dim values here. ---*/

    file << "-- Resulting non-dimensional state:\n";
    file << "Mach number (non-dim): " << config->GetMach() << "\n";
    if (viscous) {
      file << "Reynolds number (non-dim): " << config->GetReynolds() << ". Re length: " << config->GetLengthReynolds();
      if (siUnits) file << " m.\n";
      else file << " ft.\n";
    }
    if (gravity) {
      file << "Froude number (non-dim): " << config->GetFroude() << "\n";
      file << "Lenght of the baseline wave (non-dim): " << 2.0 * PI_NUMBER * config->GetFroude() * config->GetFroude()
           << "\n";
    }

    file << "Specific gas constant (non-dim): " << config->GetGasConstantND() << "\n";
    file << "Free-stream temperature (non-dim): " << config->GetTemperatureFreeStreamND() << "\n";
    file << "Free-stream pressure (non-dim): " << config->GetPressureFreeStreamND() << "\n";
    file << "Free-stream density (non-dim): " << config->GetDensityFreeStreamND() << "\n";

    if (nDim == 2) {
      file << "Free-stream velocity (non-dim): (" << config->GetVelocityFreeStreamND()[0] << ", ";
      file << config->GetVelocityFreeStreamND()[1] << "). ";
    } else {
      file << "Free-stream velocity (non-dim): (" << config->GetVelocityFreeStreamND()[0] << ", ";
      file << config->GetVelocityFreeStreamND()[1] << ", " << config->GetVelocityFreeStreamND()[2] << "). ";
    }
    file << "Magnitude: " << config->GetModVelFreeStreamND() << "\n";
    file << "Free-stream total energy per unit mass (non-dim): " << config->GetEnergyFreeStreamND() << "\n";

    if (viscous) {
      file << "Free-stream viscosity (non-dim): " << config->GetViscosityFreeStreamND() << "\n";
      if (turbulent) {
        file << "Free-stream turb. kinetic energy (non-dim): " << config->GetTkeFreeStreamND() << "\n";
        file << "Free-stream specific dissipation (non-dim): " << config->GetOmegaFreeStreamND() << "\n";
      }
    }

    if (unsteady) {
      file << "Total time (non-dim): " << config->GetTotalUnstTimeND() << "\n";
      file << "Time step (non-dim): " << config->GetDeltaUnstTimeND() << "\n";
    }

  } else {

    /*--- Incompressible version of the console output ---*/

    const bool energy = config->GetEnergyEquation();
    const bool boussinesq = (config->GetKindDensityModel() == IncDensitymodel::BOUSSINESQ);

    if (config->GetRefIncNonDim() == DIMENSIONAL) {
      file << "Viscous and Inviscid flow: rho_ref, vel_ref, temp_ref, p_ref\n";
      file << "are set to 1.0 in order to perform a dimensional calculation.\n";
    } else if (config->GetRefIncNonDim() == INITIAL_VALUES) {
      file << "Viscous and Inviscid flow: rho_ref, vel_ref, and temp_ref\n";
      file << "are based on the initial values, p_ref = rho_ref*vel_ref^2.\n";
    } else if (config->GetRefIncNonDim() == REFERENCE_VALUES) {
      file << "Viscous and Inviscid flow: rho_ref, vel_ref, and temp_ref\n";
      file << "are user-provided reference values, p_ref = rho_ref*vel_ref^2.\n";
    }
    if (dynamicGrid)
      file << "Force coefficients computed using MACH_MOTION.\n";
    else
      file << "Force coefficients computed using initial values.\n";

    file << "The reference area for force coeffs. is " << config->GetRefArea() << " m^2.\n";
    file << "The reference length for force coeffs. is " << config->GetRefLength() << " m.\n";

    file << "The pressure is decomposed into thermodynamic and dynamic components.\n";
    file << "The initial value of the dynamic pressure is 0.\n";

    file << "Mach number: " << config->GetMach();
    if (config->GetKindFluidModel() == CONSTANT_DENSITY) {
      file << ", computed using the Bulk modulus.\n";
    } else {
      file << ", computed using fluid speed of sound.\n";
    }
    file << "For external flows, the initial state is imposed at the far-field.\n";
    file << "Angle of attack (deg): " << config->GetAoA() << ", computed using the initial velocity.\n";
    file << "Side slip angle (deg): " << config->GetAoS() << ", computed using the initial velocity.\n";

    if (viscous) {
      file << "Reynolds number per meter: " << config->GetReynolds() << ", computed using initial values.\n";
      file << "Reynolds number is a byproduct of inputs only (not used internally).\n";
    }
    file << "SI units only. The grid should be dimensional (meters).\n";

    switch (config->GetKindDensityModel()) {
      case IncDensitymodel::CONSTANT:
        if (energy)
          file << "Energy equation is active and decoupled.\n";
        else
          file << "No energy equation.\n";
        break;

      case IncDensitymodel::BOUSSINESQ:
        if (energy) file << "Energy equation is active and coupled through Boussinesq approx.\n";
        break;

      case IncDensitymodel::VARIABLE:
        if (energy) file << "Energy equation is active and coupled for variable density.\n";
        break;

      case IncDensitymodel::FLAMELET:
        file << "Density is obtained through flamelet manifold.\n";
        break;
    }

    file << "-- Input conditions:\n";

    switch (config->GetKindFluidModel()) {
      case CONSTANT_DENSITY:
        file << "Fluid Model: CONSTANT_DENSITY \n";
        if (energy) {
          file << "Specific heat at constant pressure (Cp): " << config->GetSpecificHeatCp() << " N.m/kg.K.\n";
        }
        if (boussinesq) file << "Thermal expansion coefficient: " << config->GetThermalExpansionCoeff() << " K^-1.\n";
        file << "Thermodynamic pressure not required.\n";
        break;

      case INC_IDEAL_GAS:
        file << "Fluid Model: INC_IDEAL_GAS \n";
        file << "Variable density incompressible flow using ideal gas law.\n";
        file << "Density is a function of temperature (constant thermodynamic pressure).\n";
        file << "Specific heat at constant pressure (Cp): " << config->GetSpecificHeatCp() << " N.m/kg.K.\n";
        file << "Molecular weight : " << config->GetMolecularWeight() << " g/mol\n";
        file << "Specific gas constant: " << config->GetGasConstant() << " N.m/kg.K.\n";
        file << "Thermodynamic pressure: " << config->GetPressureThermodynamic();
        if (siUnits) file << " Pa.\n";
        else file << " psf.\n";
        break;

      case FLUID_MIXTURE:
        file << "Fluid Model: FLUID_MIXTURE \n";
        file << "Variable density incompressible flow using ideal gas law.\n";
        file << "Density is a function of temperature (constant thermodynamic pressure).\n";
        file << "Specific heat at constant pressure (Cp): " << config->GetSpecificHeatCp() << " N.m/kg.K.\n";
        file << "Molecular weight : " << config->GetMolecularWeight() << " g/mol\n";
        file << "Specific gas constant: " << config->GetGasConstant() << " N.m/kg.K.\n";
        file << "Thermodynamic pressure: " << config->GetPressureThermodynamic();
        if (siUnits) file << " Pa.\n";
        else file << " psf.\n";
        break;

      case FLUID_FLAMELET:
        file << "Fluid model: FLUID_FLAMELET \n";
        if (siUnits) file << " Pa.\n";
        else file << " psf.\n";
        break;

      case INC_IDEAL_GAS_POLY:
        file << "Fluid Model: INC_IDEAL_GAS_POLY \n";
        file << "Variable density incompressible flow using ideal gas law.\n";
        file << "Density is a function of temperature (constant thermodynamic pressure).\n";
        file << "Molecular weight: " << config->GetMolecularWeight() << " g/mol.\n";
        file << "Specific gas constant: " << config->GetGasConstant() << " N.m/kg.K.\n";
        file << "Specific gas constant (non-dim): " << config->GetGasConstantND() << "\n";
        file << "Thermodynamic pressure: " << config->GetPressureThermodynamic();
        if (siUnits) file << " Pa.\n";
        else file << " psf.\n";
        file << "Cp(T) polynomial coefficients: \n  (";
        for (unsigned short iVar = 0; iVar < config->GetnPolyCoeffs(); iVar++) {
          file << config->GetCpPolyCoeff(iVar);
          if (iVar < config->GetnPolyCoeffs() - 1) file << ", ";
        }
        file << ").\n";
        file << "Cp(T) polynomial coefficients (non-dim.): \n  (";
        for (unsigned short iVar = 0; iVar < config->GetnPolyCoeffs(); iVar++) {
          file << config->GetCpPolyCoeffND(iVar);
          if (iVar < config->GetnPolyCoeffs() - 1) file << ", ";
        }
        file << ").\n";
        break;
    }
    if (viscous) {
      switch (config->GetKindViscosityModel()) {
        case VISCOSITYMODEL::CONSTANT:
          file << "Viscosity Model: CONSTANT_VISCOSITY  \n";
          file << "Constant Laminar Viscosity: " << config->GetMuConstant();
          if (siUnits) file << " N.s/m^2.\n";
          else file << " lbf.s/ft^2.\n";
          file << "Laminar Viscosity (non-dim): " << config->GetMuConstantND() << "\n";
          break;

        case VISCOSITYMODEL::FLAMELET:
          file << "Viscosity Model: FLAMELET  \n";
          if (siUnits) file << " N.s/m^2.\n";
          else file << " lbf.s/ft^2.\n";
          file << "Laminar Viscosity (non-dim): " << config->GetMuConstantND() << "\n";
          break;

        case VISCOSITYMODEL::COOLPROP:
          file << "Viscosity Model: CoolProp \n";
          break;

        case VISCOSITYMODEL::CANTERA:
          file << "Viscosity Model: CANTERA  \n";
          if (siUnits) file << " N.s/m^2.\n";
          else file << " lbf.s/ft^2.\n";
          file << "Laminar Viscosity (non-dim): " << config->GetMuConstantND() << "\n";
          break;

        case VISCOSITYMODEL::SUTHERLAND:
          file << "Viscosity Model: SUTHERLAND \n";
          file << "Ref. Laminar Viscosity: " << config->GetMuRef();
          if (siUnits) file << " N.s/m^2.\n";
          else file << " lbf.s/ft^2.\n";
          file << "Ref. Temperature: " << config->GetMuTemperatureRef();
          if (siUnits) file << " K.\n";
          else file << " R.\n";
          file << "Sutherland Constant: " << config->GetMuS();
          if (siUnits) file << " K.\n";
          else file << " R.\n";
          file << "Laminar Viscosity (non-dim): " << config->GetMuConstantND() << "\n";
          file << "Ref. Temperature (non-dim): " << config->GetMuTemperatureRefND() << "\n";
          file << "Sutherland constant (non-dim): " << config->GetMuSND() << "\n";
          break;

        case VISCOSITYMODEL::POLYNOMIAL:
          file << "Viscosity Model: POLYNOMIAL_VISCOSITY  \n";
          file << "Mu(T) polynomial coefficients: \n  (";
          for (unsigned short iVar = 0; iVar < config->GetnPolyCoeffs(); iVar++) {
            file << config->GetMuPolyCoeff(iVar);
            if (iVar < config->GetnPolyCoeffs() - 1) file << ", ";
          }
          file << ").\n";
          file << "Mu(T) polynomial coefficients (non-dim.): \n  (";
          for (unsigned short iVar = 0; iVar < config->GetnPolyCoeffs(); iVar++) {
            file << config->GetMuPolyCoeffND(iVar);
            if (iVar < config->GetnPolyCoeffs() - 1) file << ", ";
          }
          file << ").\n";
          break;
      }

      if (energy) {
        switch (config->GetKindConductivityModel()) {
          case CONDUCTIVITYMODEL::CONSTANT_PRANDTL:
            file << "Conductivity Model: CONSTANT_PRANDTL  \n";
            file << "Prandtl (Laminar): " << config->GetPrandtlLam() << "\n";
            break;

          case CONDUCTIVITYMODEL::CONSTANT:
            file << "Conductivity Model: CONSTANT \n";
            file << "Molecular Conductivity: " << config->GetThermalConductivityConstant() << " W/m^2.K.\n";
            file << "Molecular Conductivity (non-dim): " << config->GetThermalConductivityConstantND() << "\n";
            break;
          case CONDUCTIVITYMODEL::COOLPROP:
            file << "Conductivity Model: COOLPROP \n";
            break;

          case CONDUCTIVITYMODEL::FLAMELET:
            file << "Conductivity Model: FLAMELET \n";
            file << "Molecular Conductivity units: "  << " W/m^2.K.\n";
            file << "Molecular Conductivity (non-dim): " << config->GetThermalConductivityConstantND() << "\n";
            break;

          case CONDUCTIVITYMODEL::CANTERA:
            file << "Conductivity Model: CANTERA \n";
            file << "Molecular Conductivity units: "  << " W/m^2.K.\n";
            file << "Molecular Conductivity (non-dim): " << config->GetThermalConductivityConstantND() << "\n";
            break;

          case CONDUCTIVITYMODEL::POLYNOMIAL:
            file << "Viscosity Model: POLYNOMIAL \n";
            file << "Kt(T) polynomial coefficients: \n  (";
            for (unsigned short iVar = 0; iVar < config->GetnPolyCoeffs(); iVar++) {
              file << config->GetKtPolyCoeff(iVar);
              if (iVar < config->GetnPolyCoeffs() - 1) file << ", ";
            }
            file << ").\n";
            file << "Kt(T) polynomial coefficients (non-dim.): \n  (";
            for (unsigned short iVar = 0; iVar < config->GetnPolyCoeffs(); iVar++) {
              file << config->GetKtPolyCoeffND(iVar);
              if (iVar < config->GetnPolyCoeffs() - 1) file << ", ";
            }
            file << ").\n";
            break;
        }

        if (turbulent) {
          switch (config->GetKindConductivityModelTurb()) {
            case ConductivitymodelTurb::CONSTANT_PRANDTL:
              file << "Turbulent Conductivity Model: CONSTANT_PRANDTL  \n";
              file << "Turbulent Prandtl: " << config->GetPrandtlTurb() << "\n";
              break;
            case ConductivitymodelTurb::NONE:
              file << "Turbulent Conductivity Model: CONDUCTIVITYMODEL_TURB::NONE \n";
              file << "No turbulent component in effective thermal conductivity.\n";
              break;
          }
        }
      }
    }

    if (config->GetKindFluidModel() == CONSTANT_DENSITY) {
      file << "Bulk modulus: " << config->GetBulkModulus();
      if (siUnits) file << " Pa.\n";
      else file << " psf.\n";
    }

    file << "Initial dynamic pressure: " << config->GetPressureFreeStream();
    if (siUnits) file << " Pa.\n";
    else file << " psf.\n";

    file << "Initial total pressure: "
         << config->GetPressureFreeStream() +
                0.5 * config->GetDensityFreeStream() * config->GetModVelFreeStream() * config->GetModVelFreeStream();
    if (siUnits) file << " Pa.\n";
    else file << " psf.\n";

    if (energy) {
      file << "Initial temperature: " << config->GetTemperatureFreeStream();
      if (siUnits) file << " K.\n";
      else file << " R.\n";
    }

    file << "Initial density: " << config->GetDensityFreeStream();
    if (siUnits) file << " kg/m^3.\n";
    else file << " slug/ft^3.\n";

    file << "Free-stream velocity: (" << config->GetVelocityFreeStream()[0];
    file << ", " << config->GetVelocityFreeStream()[1];
    if (nDim == 3) {
      file << ", " << config->GetVelocityFreeStream()[2];
    }
    if (siUnits) file << ") m/s. ";
    else file << ") ft/s. ";

    file << "Magnitude: " << config->GetModVelFreeStream();
    if (siUnits) file << " m/s.\n";
    else file << " ft/s.\n";

    if (viscous) {
      file << "Initial laminar viscosity: " << config->GetViscosityFreeStream();
      if (siUnits) file << " N.s/m^2.\n";
      else file << " lbf.s/ft^2.\n";
      if (turbulent) {
        file << "Initial turb. kinetic energy per unit mass: " << config->GetTkeFreeStream();
        if (siUnits) file << " m^2/s^2.\n";
        else file << " ft^2/s^2.\n";
        file << "Initial specific dissipation: " << config->GetOmegaFreeStream();
        if (siUnits) file << " 1/s.\n";
        else file << " 1/s.\n";
      }
    }

    if (unsteady) {
      file << "Total time: " << config->GetTotalUnstTime() << " s. Time step: " << config->GetDeltaUnstTime()
           << " s.\n";
    }

    /*--- Print out reference values. ---*/

    file << "-- Reference values:\n";

    if (config->GetKindFluidModel() != CONSTANT_DENSITY) {
      file << "Reference specific gas constant: " << config->GetGasConstantRef();
      if (siUnits) file << " N.m/kg.K.\n";
      else file << " lbf.ft/slug.R.\n";
    } else {
      if (energy) {
        file << "Reference specific heat: " << config->GetGasConstantRef();
        if (siUnits) file << " N.m/kg.K.\n";
        else file << " lbf.ft/slug.R.\n";
      }
    }

    file << "Reference pressure: " << config->GetPressureRef();
    if (siUnits) file << " Pa.\n";
    else file << " psf.\n";

    if (energy) {
      file << "Reference temperature: " << config->GetTemperatureRef();
      if (siUnits) file << " K.\n";
      else file << " R.\n";
    }

    file << "Reference density: " << config->GetDensityRef();
    if (siUnits) file << " kg/m^3.\n";
    else file << " slug/ft^3.\n";

    file << "Reference velocity: " << config->GetVelocityRef();
    if (siUnits) file << " m/s.\n";
    else file << " ft/s.\n";

    file << "Reference length: " << config->GetLengthRef();
    if (siUnits) file << " m.\n";
    else file << " in.\n";

    if (viscous) {
      file << "Reference viscosity: " << config->GetViscosityRef();
      if (siUnits) file << " N.s/m^2.\n";
      else file << " lbf.s/ft^2.\n";
    }

    if (unsteady) file << "Reference time: " << config->GetTimeRef() << " s.\n";

    /*--- Print out resulting non-dim values here. ---*/

    file << "-- Resulting non-dimensional state:\n";
    file << "Mach number (non-dim): " << config->GetMach() << "\n";
    if (viscous) {
      file << "Reynolds number (per m): " << config->GetReynolds() << "\n";
    }

    if (config->GetKindFluidModel() != CONSTANT_DENSITY) {
      file << "Specific gas constant (non-dim): " << config->GetGasConstantND() << "\n";
      file << "Initial thermodynamic pressure (non-dim): " << config->GetPressureThermodynamicND() << "\n";
    } else {
      if (energy) {
        file << "Specific heat at constant pressure (non-dim): " << config->GetSpecificHeatCpND() << "\n";
        if (boussinesq)
          file << "Thermal expansion coefficient (non-dim.): " << config->GetThermalExpansionCoeffND() << " K^-1.\n";
      }
    }

    if (energy) file << "Initial temperature (non-dim): " << config->GetTemperatureFreeStreamND() << "\n";
    file << "Initial pressure (non-dim): " << config->GetPressureFreeStreamND() << "\n";
    file << "Initial density (non-dim): " << config->GetDensityFreeStreamND() << "\n";

    file << "Initial velocity (non-dim): (" << config->GetVelocityFreeStreamND()[0];
    file << ", " << config->GetVelocityFreeStreamND()[1];
    if (nDim == 3) {
      file << ", " << config->GetVelocityFreeStreamND()[2];
    }
    file << "). Magnitude: " << config->GetModVelFreeStreamND() << "\n";

    if (viscous) {
      file << "Initial viscosity (non-dim): " << config->GetViscosityFreeStreamND() << "\n";
      if (turbulent) {
        file << "Initial turb. kinetic energy (non-dim): " << config->GetTkeFreeStreamND() << "\n";
        file << "Initial specific dissipation (non-dim): " << config->GetOmegaFreeStreamND() << "\n";
      }
    }

    if (unsteady) {
      file << "Total time (non-dim): " << config->GetTotalUnstTimeND() << "\n";
      file << "Time step (non-dim): " << config->GetDeltaUnstTimeND() << "\n";
    }
  }

  /*--- Begin forces breakdown info. ---*/

  file << fixed;
  file << "\n\nForces breakdown:\n\n";

  if (nDim == 3) {
    su2double m = flowSolver->GetTotalCFz() / flowSolver->GetTotalCFx();
    su2double term = (totalCoPz / m) - totalCoPx;

    if (term > 0)
      file << "Center of Pressure: X=" << 1 / m << "Z-" << term << ".\n\n";
    else
      file << "Center of Pressure: X=" << 1 / m << "Z+" << fabs(term);
    if (siUnits) file << " m.\n\n";
    else file << " in.\n\n";
  } else {
    su2double m = flowSolver->GetTotalCFy() / flowSolver->GetTotalCFx();
    su2double term = (totalCoPy / m) - totalCoPx;
    if (term > 0)
      file << "Center of Pressure: X=" << 1 / m << "Y-" << term << ".\n\n";
    else
      file << "Center of Pressure: X=" << 1 / m << "Y+" << fabs(term);
    if (siUnits) file << " m.\n\n";
    else file << " in.\n\n";
  }

  /*--- Reference area and force factors. ---*/

  const su2double factor = flowSolver->GetAeroCoeffsReferenceForce();
  const su2double ref = config->GetDensityRef() * pow(config->GetVelocityRef(), 2);

  file << "NOTE: Multiply forces by the non-dimensional factor: " << factor << ", and the reference factor: " << ref
       << "\nto obtain the dimensional force.\n\n";

  file << "Total CL:    ";
  file.width(11);
  file << totalCL;
  file << " | Pressure (";
  file.width(5);
  file << SU2_TYPE::Int((invCL * 100.0) / (totalCL + EPS));
  file << "%): ";
  file.width(11);
  file << invCL;
  file << " | Friction (";
  file.width(5);
  file << SU2_TYPE::Int((viscCL * 100.0) / (totalCL + EPS));
  file << "%): ";
  file.width(11);
  file << viscCL;
  file << " | Momentum (";
  file.width(5);
  file << SU2_TYPE::Int((mntCL * 100.0) / (totalCL + EPS));
  file << "%): ";
  file.width(11);
  file << mntCL << "\n";

  file << "Total CD:    ";
  file.width(11);
  file << totalCD;
  file << " | Pressure (";
  file.width(5);
  file << SU2_TYPE::Int((invCD * 100.0) / (totalCD + EPS)) << "%): ";
  file.width(11);
  file << invCD;
  file << " | Friction (";
  file.width(5);
  file << SU2_TYPE::Int((viscCD * 100.0) / (totalCD + EPS)) << "%): ";
  file.width(11);
  file << viscCD;
  file << " | Momentum (";
  file.width(5);
  file << SU2_TYPE::Int((mntCD * 100.0) / (totalCD + EPS)) << "%): ";
  file.width(11);
  file << mntCD << "\n";

  if (nDim == 3) {
    file << "Total CSF:   ";
    file.width(11);
    file << totalCSF;
    file << " | Pressure (";
    file.width(5);
    file << SU2_TYPE::Int((invCSF * 100.0) / (totalCSF + EPS));
    file << "%): ";
    file.width(11);
    file << invCSF;
    file << " | Friction (";
    file.width(5);
    file << SU2_TYPE::Int((viscCSF * 100.0) / (totalCSF + EPS));
    file << "%): ";
    file.width(11);
    file << viscCSF;
    file << " | Momentum (";
    file.width(5);
    file << SU2_TYPE::Int((mntCSF * 100.0) / (totalCSF + EPS));
    file << "%): ";
    file.width(11);
    file << mntCSF << "\n";
  }

  file << "Total CL/CD: ";
  file.width(11);
  file << totalCEff;
  file << " | Pressure (";
  file.width(5);
  file << SU2_TYPE::Int((invCEff * 100.0) / (totalCEff + EPS));
  file << "%): ";
  file.width(11);
  file << invCEff;
  file << " | Friction (";
  file.width(5);
  file << SU2_TYPE::Int((viscCEff * 100.0) / (totalCEff + EPS));
  file << "%): ";
  file.width(11);
  file << viscCEff;
  file << " | Momentum (";
  file.width(5);
  file << SU2_TYPE::Int((mntCEff * 100.0) / (totalCEff + EPS));
  file << "%): ";
  file.width(11);
  file << mntCEff << "\n";

  if (nDim == 3) {
    file << "Total CMx:   ";
    file.width(11);
    file << totalCMx;
    file << " | Pressure (";
    file.width(5);
    file << SU2_TYPE::Int((invCMx * 100.0) / (totalCMx + EPS));
    file << "%): ";
    file.width(11);
    file << invCMx;
    file << " | Friction (";
    file.width(5);
    file << SU2_TYPE::Int((viscCMx * 100.0) / (totalCMx + EPS));
    file << "%): ";
    file.width(11);
    file << viscCMx;
    file << " | Momentum (";
    file.width(5);
    file << SU2_TYPE::Int((mntCMx * 100.0) / (totalCMx + EPS));
    file << "%): ";
    file.width(11);
    file << mntCMx << "\n";

    file << "Total CMy:   ";
    file.width(11);
    file << totalCMy;
    file << " | Pressure (";
    file.width(5);
    file << SU2_TYPE::Int((invCMy * 100.0) / (totalCMy + EPS));
    file << "%): ";
    file.width(11);
    file << invCMy;
    file << " | Friction (";
    file.width(5);
    file << SU2_TYPE::Int((viscCMy * 100.0) / (totalCMy + EPS));
    file << "%): ";
    file.width(11);
    file << viscCMy;
    file << " | Momentum (";
    file.width(5);
    file << SU2_TYPE::Int((mntCMz * 100.0) / (totalCMz + EPS));
    file << "%): ";
    file.width(11);
    file << mntCMy << "\n";
  }

  file << "Total CMz:   ";
  file.width(11);
  file << totalCMz;
  file << " | Pressure (";
  file.width(5);
  file << SU2_TYPE::Int((invCMz * 100.0) / (totalCMz + EPS));
  file << "%): ";
  file.width(11);
  file << invCMz;
  file << " | Friction (";
  file.width(5);
  file << SU2_TYPE::Int((viscCMz * 100.0) / (totalCMz + EPS));
  file << "%): ";
  file.width(11);
  file << viscCMz;
  file << " | Momentum (";
  file.width(5);
  file << SU2_TYPE::Int((mntCMz * 100.0) / (totalCMz + EPS));
  file << "%): ";
  file.width(11);
  file << mntCMz << "\n";

  file << "Total CFx:   ";
  file.width(11);
  file << totalCFx;
  file << " | Pressure (";
  file.width(5);
  file << SU2_TYPE::Int((invCFx * 100.0) / (totalCFx + EPS));
  file << "%): ";
  file.width(11);
  file << invCFx;
  file << " | Friction (";
  file.width(5);
  file << SU2_TYPE::Int((viscCFx * 100.0) / (totalCFx + EPS));
  file << "%): ";
  file.width(11);
  file << viscCFx;
  file << " | Momentum (";
  file.width(5);
  file << SU2_TYPE::Int((mntCFx * 100.0) / (totalCFx + EPS));
  file << "%): ";
  file.width(11);
  file << mntCFx << "\n";

  file << "Total CFy:   ";
  file.width(11);
  file << totalCFy;
  file << " | Pressure (";
  file.width(5);
  file << SU2_TYPE::Int((invCFy * 100.0) / (totalCFy + EPS));
  file << "%): ";
  file.width(11);
  file << invCFy;
  file << " | Friction (";
  file.width(5);
  file << SU2_TYPE::Int((viscCFy * 100.0) / (totalCFy + EPS));
  file << "%): ";
  file.width(11);
  file << viscCFy;
  file << " | Momentum (";
  file.width(5);
  file << SU2_TYPE::Int((mntCFy * 100.0) / (totalCFy + EPS));
  file << "%): ";
  file.width(11);
  file << mntCFy << "\n";

  if (nDim == 3) {
    file << "Total CFz:   ";
    file.width(11);
    file << totalCFz;
    file << " | Pressure (";
    file.width(5);
    file << SU2_TYPE::Int((invCFz * 100.0) / (totalCFz + EPS));
    file << "%): ";
    file.width(11);
    file << invCFz;
    file << " | Friction (";
    file.width(5);
    file << SU2_TYPE::Int((viscCFz * 100.0) / (totalCFz + EPS));
    file << "%): ";
    file.width(11);
    file << viscCFz;
    file << " | Momentum (";
    file.width(5);
    file << SU2_TYPE::Int((mntCFz * 100.0) / (totalCFz + EPS));
    file << "%): ";
    file.width(11);
    file << mntCFz << "\n";
  }

  file << "\n\n";

  for (auto iMarker = 0u; iMarker < nMonitoring; iMarker++) {
    file << "Surface name: " << config->GetMarkerMonitoringTagBound(iMarker) << "\n\n";

    file << "Total CL    (";
    file.width(5);
    file << SU2_TYPE::Int((surfaceCL[iMarker] * 100.0) / (totalCL + EPS));
    file << "%): ";
    file.width(11);
    file << surfaceCL[iMarker];
    file << " | Pressure (";
    file.width(5);
    file << SU2_TYPE::Int((surfaceCLInv[iMarker] * 100.0) / (surfaceCL[iMarker] + EPS));
    file << "%): ";
    file.width(11);
    file << surfaceCLInv[iMarker];
    file << " | Friction (";
    file.width(5);
    file << SU2_TYPE::Int((surfaceCLVisc[iMarker] * 100.0) / (surfaceCL[iMarker] + EPS));
    file << "%): ";
    file.width(11);
    file << surfaceCLVisc[iMarker];
    file << " | Momentum (";
    file.width(5);
    file << SU2_TYPE::Int((surfaceCLMnt[iMarker] * 100.0) / (surfaceCL[iMarker] + EPS));
    file << "%): ";
    file.width(11);
    file << surfaceCLMnt[iMarker] << "\n";

    file << "Total CD    (";
    file.width(5);
    file << SU2_TYPE::Int((surfaceCD[iMarker] * 100.0) / (totalCD + EPS));
    file << "%): ";
    file.width(11);
    file << surfaceCD[iMarker];
    file << " | Pressure (";
    file.width(5);
    file << SU2_TYPE::Int((surfaceCDInv[iMarker] * 100.0) / (surfaceCD[iMarker] + EPS));
    file << "%): ";
    file.width(11);
    file << surfaceCDInv[iMarker];
    file << " | Friction (";
    file.width(5);
    file << SU2_TYPE::Int((surfaceCDVisc[iMarker] * 100.0) / (surfaceCD[iMarker] + EPS));
    file << "%): ";
    file.width(11);
    file << surfaceCDVisc[iMarker];
    file << " | Momentum (";
    file.width(5);
    file << SU2_TYPE::Int((surfaceCDMnt[iMarker] * 100.0) / (surfaceCD[iMarker] + EPS));
    file << "%): ";
    file.width(11);
    file << surfaceCDMnt[iMarker] << "\n";

    if (nDim == 3) {
      file << "Total CSF   (";
      file.width(5);
      file << SU2_TYPE::Int((surfaceCSF[iMarker] * 100.0) / (totalCSF + EPS));
      file << "%): ";
      file.width(11);
      file << surfaceCSF[iMarker];
      file << " | Pressure (";
      file.width(5);
      file << SU2_TYPE::Int((surfaceCSFInv[iMarker] * 100.0) / (surfaceCSF[iMarker] + EPS));
      file << "%): ";
      file.width(11);
      file << surfaceCSFInv[iMarker];
      file << " | Friction (";
      file.width(5);
      file << SU2_TYPE::Int((surfaceCSFVisc[iMarker] * 100.0) / (surfaceCSF[iMarker] + EPS));
      file << "%): ";
      file.width(11);
      file << surfaceCSFVisc[iMarker];
      file << " | Momentum (";
      file.width(5);
      file << SU2_TYPE::Int((surfaceCSFMnt[iMarker] * 100.0) / (surfaceCSF[iMarker] + EPS));
      file << "%): ";
      file.width(11);
      file << surfaceCSFMnt[iMarker] << "\n";
    }

    file << "Total CL/CD (";
    file.width(5);
    file << SU2_TYPE::Int((surfaceCEff[iMarker] * 100.0) / (totalCEff + EPS));
    file << "%): ";
    file.width(11);
    file << surfaceCEff[iMarker];
    file << " | Pressure (";
    file.width(5);
    file << SU2_TYPE::Int((surfaceCEffInv[iMarker] * 100.0) / (surfaceCEff[iMarker] + EPS));
    file << "%): ";
    file.width(11);
    file << surfaceCEffInv[iMarker];
    file << " | Friction (";
    file.width(5);
    file << SU2_TYPE::Int((surfaceCEffVisc[iMarker] * 100.0) / (surfaceCEff[iMarker] + EPS));
    file << "%): ";
    file.width(11);
    file << surfaceCEffVisc[iMarker];
    file << " | Momentum (";
    file.width(5);
    file << SU2_TYPE::Int((surfaceCEffMnt[iMarker] * 100.0) / (surfaceCEff[iMarker] + EPS));
    file << "%): ";
    file.width(11);
    file << surfaceCEffMnt[iMarker] << "\n";

    if (nDim == 3) {
      file << "Total CMx   (";
      file.width(5);
      file << SU2_TYPE::Int((surfaceCMx[iMarker] * 100.0) / (totalCMx + EPS));
      file << "%): ";
      file.width(11);
      file << surfaceCMx[iMarker];
      file << " | Pressure (";
      file.width(5);
      file << SU2_TYPE::Int((surfaceCMxInv[iMarker] * 100.0) / (surfaceCMx[iMarker] + EPS));
      file << "%): ";
      file.width(11);
      file << surfaceCMxInv[iMarker];
      file << " | Friction (";
      file.width(5);
      file << SU2_TYPE::Int((surfaceCMxVisc[iMarker] * 100.0) / (surfaceCMx[iMarker] + EPS));
      file << "%): ";
      file.width(11);
      file << surfaceCMxVisc[iMarker];
      file << " | Momentum (";
      file.width(5);
      file << SU2_TYPE::Int((surfaceCMxMnt[iMarker] * 100.0) / (surfaceCMx[iMarker] + EPS));
      file << "%): ";
      file.width(11);
      file << surfaceCMxMnt[iMarker] << "\n";

      file << "Total CMy   (";
      file.width(5);
      file << SU2_TYPE::Int((surfaceCMy[iMarker] * 100.0) / (totalCMy + EPS));
      file << "%): ";
      file.width(11);
      file << surfaceCMy[iMarker];
      file << " | Pressure (";
      file.width(5);
      file << SU2_TYPE::Int((surfaceCMyInv[iMarker] * 100.0) / (surfaceCMy[iMarker] + EPS));
      file << "%): ";
      file.width(11);
      file << surfaceCMyInv[iMarker];
      file << " | Friction (";
      file.width(5);
      file << SU2_TYPE::Int((surfaceCMyVisc[iMarker] * 100.0) / (surfaceCMy[iMarker] + EPS));
      file << "%): ";
      file.width(11);
      file << surfaceCMyVisc[iMarker];
      file << " | Momentum (";
      file.width(5);
      file << SU2_TYPE::Int((surfaceCMyMnt[iMarker] * 100.0) / (surfaceCMy[iMarker] + EPS));
      file << "%): ";
      file.width(11);
      file << surfaceCMyMnt[iMarker] << "\n";
    }

    file << "Total CMz   (";
    file.width(5);
    file << SU2_TYPE::Int((surfaceCMz[iMarker] * 100.0) / (totalCMz + EPS));
    file << "%): ";
    file.width(11);
    file << surfaceCMz[iMarker];
    file << " | Pressure (";
    file.width(5);
    file << SU2_TYPE::Int((surfaceCMzInv[iMarker] * 100.0) / (surfaceCMz[iMarker] + EPS));
    file << "%): ";
    file.width(11);
    file << surfaceCMzInv[iMarker];
    file << " | Friction (";
    file.width(5);
    file << SU2_TYPE::Int((surfaceCMzVisc[iMarker] * 100.0) / (surfaceCMz[iMarker] + EPS));
    file << "%): ";
    file.width(11);
    file << surfaceCMzVisc[iMarker];
    file << " | Momentum (";
    file.width(5);
    file << SU2_TYPE::Int((surfaceCMzMnt[iMarker] * 100.0) / (surfaceCMz[iMarker] + EPS));
    file << "%): ";
    file.width(11);
    file << surfaceCMzMnt[iMarker] << "\n";

    file << "Total CFx   (";
    file.width(5);
    file << SU2_TYPE::Int((surfaceCFx[iMarker] * 100.0) / (totalCFx + EPS));
    file << "%): ";
    file.width(11);
    file << surfaceCFx[iMarker];
    file << " | Pressure (";
    file.width(5);
    file << SU2_TYPE::Int((surfaceCFxInv[iMarker] * 100.0) / (surfaceCFx[iMarker] + EPS));
    file << "%): ";
    file.width(11);
    file << surfaceCFxInv[iMarker];
    file << " | Friction (";
    file.width(5);
    file << SU2_TYPE::Int((surfaceCFxVisc[iMarker] * 100.0) / (surfaceCFx[iMarker] + EPS));
    file << "%): ";
    file.width(11);
    file << surfaceCFxVisc[iMarker];
    file << " | Momentum (";
    file.width(5);
    file << SU2_TYPE::Int((surfaceCFxMnt[iMarker] * 100.0) / (surfaceCFx[iMarker] + EPS));
    file << "%): ";
    file.width(11);
    file << surfaceCFxMnt[iMarker] << "\n";

    file << "Total CFy   (";
    file.width(5);
    file << SU2_TYPE::Int((surfaceCFy[iMarker] * 100.0) / (totalCFy + EPS));
    file << "%): ";
    file.width(11);
    file << surfaceCFy[iMarker];
    file << " | Pressure (";
    file.width(5);
    file << SU2_TYPE::Int((surfaceCFyInv[iMarker] * 100.0) / (surfaceCFy[iMarker] + EPS));
    file << "%): ";
    file.width(11);
    file << surfaceCFyInv[iMarker];
    file << " | Friction (";
    file.width(5);
    file << SU2_TYPE::Int((surfaceCFyVisc[iMarker] * 100.0) / (surfaceCFy[iMarker] + EPS));
    file << "%): ";
    file.width(11);
    file << surfaceCFyVisc[iMarker];
    file << " | Momentum (";
    file.width(5);
    file << SU2_TYPE::Int((surfaceCFyMnt[iMarker] * 100.0) / (surfaceCFy[iMarker] + EPS));
    file << "%): ";
    file.width(11);
    file << surfaceCFyMnt[iMarker] << "\n";

    if (nDim == 3) {
      file << "Total CFz   (";
      file.width(5);
      file << SU2_TYPE::Int((surfaceCFz[iMarker] * 100.0) / (totalCFz + EPS));
      file << "%): ";
      file.width(11);
      file << surfaceCFz[iMarker];
      file << " | Pressure (";
      file.width(5);
      file << SU2_TYPE::Int((surfaceCFzInv[iMarker] * 100.0) / (surfaceCFz[iMarker] + EPS));
      file << "%): ";
      file.width(11);
      file << surfaceCFzInv[iMarker];
      file << " | Friction (";
      file.width(5);
      file << SU2_TYPE::Int((surfaceCFzVisc[iMarker] * 100.0) / (surfaceCFz[iMarker] + EPS));
      file << "%): ";
      file.width(11);
      file << surfaceCFzVisc[iMarker];
      file << " | Momentum (";
      file.width(5);
      file << SU2_TYPE::Int((surfaceCFzMnt[iMarker] * 100.0) / (surfaceCFz[iMarker] + EPS));
      file << "%): ";
      file.width(11);
      file << surfaceCFzMnt[iMarker] << "\n";
    }

    file << "\n";
  }
  // clang-format on
}

bool CFlowOutput::WriteVolumeOutput(CConfig* config, unsigned long iter, bool forceWriting, unsigned short iFile) {
  bool writeRestart = false;
  auto fileFormat = config->GetVolumeOutputFiles();

  if (config->GetTimeDomain()) {
    if (((config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
         (config->GetTimeMarching() == TimeMarching::TIME_STEPPING)) &&
        ((iter == 0) || (iter % config->GetVolumeOutputFrequency(iFile) == 0))) {
      return true;
    }

    /* check if we want to write a restart file*/
    if (fileFormat[iFile] == OutputType::RESTART_ASCII || fileFormat[iFile] == OutputType::RESTART_BINARY ||
        fileFormat[iFile] == OutputType::CSV) {
      writeRestart = true;
    }

    /* only write 'double' files for the restart files */
    if ((config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND) &&
        ((iter == 0) || (iter % config->GetVolumeOutputFrequency(iFile) == 0) ||
         (((iter + 1) % config->GetVolumeOutputFrequency(iFile) == 0) &&
          writeRestart) ||  // Restarts need 2 old solutions.
         (((iter + 2) == config->GetnTimeIter()) &&
          writeRestart))) {  // The last timestep is written anyway but one needs the step before for restarts.
      return true;
    }
  } else {
    if (config->GetFixedCLMode() && config->GetFiniteDifferenceMode()) return false;
    return ((iter > 0) && iter % config->GetVolumeOutputFrequency(iFile) == 0) || forceWriting;
  }

  return forceWriting;
}

void CFlowOutput::SetTimeAveragedFields(const CConfig* config) {
  AddVolumeOutput("MEAN_DENSITY", "MeanDensity", "TIME_AVERAGE", "Mean density");
  AddVolumeOutput("MEAN_VELOCITY-X", "MeanVelocity_x", "TIME_AVERAGE", "Mean velocity x-component");
  AddVolumeOutput("MEAN_VELOCITY-Y", "MeanVelocity_y", "TIME_AVERAGE", "Mean velocity y-component");
  if (nDim == 3) AddVolumeOutput("MEAN_VELOCITY-Z", "MeanVelocity_z", "TIME_AVERAGE", "Mean velocity z-component");

  AddVolumeOutput("MEAN_PRESSURE", "MeanPressure", "TIME_AVERAGE", "Mean pressure");
  AddVolumeOutput("MEAN_SKIN_FRICTION-X", "MeanSkinFriction_x", "TIME_AVERAGE", "Mean skin friction x-component");
  AddVolumeOutput("MEAN_SKIN_FRICTION-Y", "MeanSkinFriction_y", "TIME_AVERAGE", "Mean skin friction y-component");
  if (nDim == 3)
    AddVolumeOutput("MEAN_SKIN_FRICTION-Z", "MeanSkinFriction_z", "TIME_AVERAGE", "Mean skin friction z-component");

  AddVolumeOutput("RMS_U", "RMS[u]", "TIME_AVERAGE", "RMS u");
  AddVolumeOutput("RMS_V", "RMS[v]", "TIME_AVERAGE", "RMS v");
  AddVolumeOutput("RMS_UV", "RMS[uv]", "TIME_AVERAGE", "RMS uv");
  AddVolumeOutput("RMS_P", "RMS[Pressure]", "TIME_AVERAGE", "RMS Pressure");
  AddVolumeOutput("UUPRIME", "u'u'", "TIME_AVERAGE", "Mean Reynolds-stress component u'u'");
  AddVolumeOutput("VVPRIME", "v'v'", "TIME_AVERAGE", "Mean Reynolds-stress component v'v'");
  AddVolumeOutput("UVPRIME", "u'v'", "TIME_AVERAGE", "Mean Reynolds-stress component u'v'");
  AddVolumeOutput("PPRIME", "p'p'", "TIME_AVERAGE", "Mean pressure fluctuation p'p'");
  if (nDim == 3) {
    AddVolumeOutput("RMS_W", "RMS[w]", "TIME_AVERAGE", "RMS u");
    AddVolumeOutput("RMS_UW", "RMS[uw]", "TIME_AVERAGE", "RMS uw");
    AddVolumeOutput("RMS_VW", "RMS[vw]", "TIME_AVERAGE", "RMS vw");
    AddVolumeOutput("WWPRIME", "w'w'", "TIME_AVERAGE", "Mean Reynolds-stress component w'w'");
    AddVolumeOutput("UWPRIME", "w'u'", "TIME_AVERAGE", "Mean Reynolds-stress component w'u'");
    AddVolumeOutput("VWPRIME", "w'v'", "TIME_AVERAGE", "Mean Reynolds-stress component w'v'");
  }

  if (config->GetKindTurbModel() != TurbModel::NONE) {
    AddVolumeOutput("MODELED_REYNOLDS_STRESS_XX", "ModeledReynoldsStress_XX", "TIME_AVERAGE",
                    "Modeled Reynolds stress xx-component");
    AddVolumeOutput("MODELED_REYNOLDS_STRESS_YY", "ModeledReynoldsStress_YY", "TIME_AVERAGE",
                    "Modeled Reynolds stress yy-component");
    AddVolumeOutput("MODELED_REYNOLDS_STRESS_XY", "ModeledReynoldsStress_XY", "TIME_AVERAGE",
                    "Modeled Reynolds stress xy-component");
    if (nDim == 3) {
      AddVolumeOutput("MODELED_REYNOLDS_STRESS_ZZ", "ModeledReynoldsStress_ZZ", "TIME_AVERAGE",
                      "Modeled Reynolds stress zz-component");
      AddVolumeOutput("MODELED_REYNOLDS_STRESS_XZ", "ModeledReynoldsStress_XZ", "TIME_AVERAGE",
                      "Modeled Reynolds stress xz-component");
      AddVolumeOutput("MODELED_REYNOLDS_STRESS_YZ", "ModeledReynoldsStress_YZ", "TIME_AVERAGE",
                      "Modeled Reynolds stress yz-component");
    }

    if (config->GetSBSParam().stochasticBackscatter) {
      AddVolumeOutput("STOCHASTIC_REYNOLDS_STRESS_XY", "StochasticReynoldsStress_XY", "TIME_AVERAGE",
                      "Stochastic Reynolds stress xy-component");
      AddVolumeOutput("STOCHASTIC_REYNOLDS_STRESS_XZ", "StochasticReynoldsStress_XZ", "TIME_AVERAGE",
                      "Stochastic Reynolds stress xz-component");
      AddVolumeOutput("STOCHASTIC_REYNOLDS_STRESS_YZ", "StochasticReynoldsStress_YZ", "TIME_AVERAGE",
                      "Stochastic Reynolds stress yz-component");
    }
  }
}

void CFlowOutput::LoadTimeAveragedData(unsigned long iPoint, const CVariable* nodeFlow, const CVariable* nodeTurb,
                                       const CConfig* config) {
  SetAvgVolumeOutputValue("MEAN_DENSITY", iPoint, nodeFlow->GetDensity(iPoint));
  SetAvgVolumeOutputValue("MEAN_VELOCITY-X", iPoint, nodeFlow->GetVelocity(iPoint, 0));
  SetAvgVolumeOutputValue("MEAN_VELOCITY-Y", iPoint, nodeFlow->GetVelocity(iPoint, 1));
  if (nDim == 3) SetAvgVolumeOutputValue("MEAN_VELOCITY-Z", iPoint, nodeFlow->GetVelocity(iPoint, 2));

  SetAvgVolumeOutputValue("MEAN_PRESSURE", iPoint, nodeFlow->GetPressure(iPoint));
  SetAvgVolumeOutputValue("RMS_U", iPoint, pow(nodeFlow->GetVelocity(iPoint, 0), 2));
  SetAvgVolumeOutputValue("RMS_V", iPoint, pow(nodeFlow->GetVelocity(iPoint, 1), 2));
  SetAvgVolumeOutputValue("RMS_UV", iPoint, nodeFlow->GetVelocity(iPoint, 0) * nodeFlow->GetVelocity(iPoint, 1));
  SetAvgVolumeOutputValue("RMS_P", iPoint, pow(nodeFlow->GetPressure(iPoint), 2));
  if (nDim == 3) {
    SetAvgVolumeOutputValue("RMS_W", iPoint, pow(nodeFlow->GetVelocity(iPoint, 2), 2));
    SetAvgVolumeOutputValue("RMS_VW", iPoint, nodeFlow->GetVelocity(iPoint, 2) * nodeFlow->GetVelocity(iPoint, 1));
    SetAvgVolumeOutputValue("RMS_UW", iPoint, nodeFlow->GetVelocity(iPoint, 2) * nodeFlow->GetVelocity(iPoint, 0));
  }

  const su2double umean = GetVolumeOutputValue("MEAN_VELOCITY-X", iPoint);
  const su2double uumean = GetVolumeOutputValue("RMS_U", iPoint);
  const su2double vmean = GetVolumeOutputValue("MEAN_VELOCITY-Y", iPoint);
  const su2double vvmean = GetVolumeOutputValue("RMS_V", iPoint);
  const su2double uvmean = GetVolumeOutputValue("RMS_UV", iPoint);
  const su2double pmean = GetVolumeOutputValue("MEAN_PRESSURE", iPoint);
  const su2double ppmean = GetVolumeOutputValue("RMS_P", iPoint);

  SetVolumeOutputValue("UUPRIME", iPoint, -(umean * umean - uumean));
  SetVolumeOutputValue("VVPRIME", iPoint, -(vmean * vmean - vvmean));
  SetVolumeOutputValue("UVPRIME", iPoint, -(umean * vmean - uvmean));
  SetVolumeOutputValue("PPRIME", iPoint, -(pmean * pmean - ppmean));
  if (nDim == 3) {
    const su2double wmean = GetVolumeOutputValue("MEAN_VELOCITY-Z", iPoint);
    const su2double wwmean = GetVolumeOutputValue("RMS_W", iPoint);
    const su2double uwmean = GetVolumeOutputValue("RMS_UW", iPoint);
    const su2double vwmean = GetVolumeOutputValue("RMS_VW", iPoint);
    SetVolumeOutputValue("WWPRIME", iPoint, -(wmean * wmean - wwmean));
    SetVolumeOutputValue("UWPRIME", iPoint, -(umean * wmean - uwmean));
    SetVolumeOutputValue("VWPRIME", iPoint, -(vmean * wmean - vwmean));
  }

  if (config->GetKindTurbModel() != TurbModel::NONE) {
    const su2double rho = nodeFlow->GetDensity(iPoint);
    const su2double nuT = nodeFlow->GetEddyViscosity(iPoint) / rho;
    const auto velGrad = nodeFlow->GetVelocityGradient(iPoint);
    const su2double velDiv = velGrad(0, 0) + velGrad(1, 1) + (nDim == 3 ? velGrad(2, 2) : 0.0);
    const su2double tauXx = nuT * (2 * velGrad(0, 0) - (2.0 / 3.0) * velDiv);
    const su2double tauYy = nuT * (2 * velGrad(1, 1) - (2.0 / 3.0) * velDiv);
    const su2double tauXy = nuT * (velGrad(0, 1) + velGrad(1, 0));
    SetAvgVolumeOutputValue("MODELED_REYNOLDS_STRESS_XX", iPoint, -tauXx);
    SetAvgVolumeOutputValue("MODELED_REYNOLDS_STRESS_YY", iPoint, -tauYy);
    SetAvgVolumeOutputValue("MODELED_REYNOLDS_STRESS_XY", iPoint, -tauXy);
    if (nDim == 3) {
      const su2double tauZz = nuT * (2 * velGrad(2, 2) - (2.0 / 3.0) * velDiv);
      const su2double tauXz = nuT * (velGrad(0, 2) + velGrad(2, 0));
      const su2double tauYz = nuT * (velGrad(1, 2) + velGrad(2, 1));
      SetAvgVolumeOutputValue("MODELED_REYNOLDS_STRESS_ZZ", iPoint, -tauZz);
      SetAvgVolumeOutputValue("MODELED_REYNOLDS_STRESS_XZ", iPoint, -tauXz);
      SetAvgVolumeOutputValue("MODELED_REYNOLDS_STRESS_YZ", iPoint, -tauYz);
    }

    if (config->GetSBSParam().stochasticBackscatter) {
      const su2double desLengthscale = max(nodeFlow->GetDESLengthScale(iPoint), 1e-10);
      const su2double lesSensor = nodeFlow->GetLESMode(iPoint);
      const su2double mag = config->GetSBSParam().sbsCmag;
      const su2double threshold = config->GetSBSParam().stochFdThreshold;
      su2double tkeEstim = 0.0;
      if (lesSensor > threshold) tkeEstim = pow(nuT / desLengthscale, 2);
      const su2double csiX = nodeTurb->GetSolution(iPoint, 1);
      const su2double csiY = nodeTurb->GetSolution(iPoint, 2);
      const su2double csiZ = nodeTurb->GetSolution(iPoint, 3);
      const su2double rXy = -mag * tkeEstim * csiZ;
      const su2double rXz = +mag * tkeEstim * csiY;
      const su2double rYz = -mag * tkeEstim * csiX;
      SetAvgVolumeOutputValue("STOCHASTIC_REYNOLDS_STRESS_XY", iPoint, -rXy);
      SetAvgVolumeOutputValue("STOCHASTIC_REYNOLDS_STRESS_XY", iPoint, -rXz);
      SetAvgVolumeOutputValue("STOCHASTIC_REYNOLDS_STRESS_YZ", iPoint, -rYz);
    }
  }
}

void CFlowOutput::SetFixedCLScreenOutput(const CConfig* config) {
  PrintingToolbox::CTablePrinter fixedCLSummary(&cout);

  if (fabs(historyOutputMap["CL_DRIVER_COMMAND"].value) > 1e-16) {
    fixedCLSummary.AddColumn("Fixed CL Mode", 40);
    fixedCLSummary.AddColumn("Value", 30);
    fixedCLSummary.SetAlign(PrintingToolbox::CTablePrinter::LEFT);
    fixedCLSummary.PrintHeader();
    fixedCLSummary << "Current CL" << historyOutputMap["LIFT"].value;
    fixedCLSummary << "Target CL" << config->GetTargetCL();
    fixedCLSummary << "Previous AOA" << historyOutputMap["PREV_AOA"].value;
    if (config->GetFiniteDifferenceMode()) {
      fixedCLSummary << "Changed AoA by (Finite Difference step)" << historyOutputMap["CL_DRIVER_COMMAND"].value;
      lastInnerIter = curInnerIter - 1;
    } else
      fixedCLSummary << "Changed AoA by" << historyOutputMap["CL_DRIVER_COMMAND"].value;
    fixedCLSummary.PrintFooter();
    SetScreenHeader(config);
  }

  else if (config->GetFiniteDifferenceMode() && historyOutputMap["AOA"].value == historyOutputMap["PREV_AOA"].value) {
    fixedCLSummary.AddColumn("Fixed CL Mode (Finite Difference)", 40);
    fixedCLSummary.AddColumn("Value", 30);
    fixedCLSummary.SetAlign(PrintingToolbox::CTablePrinter::LEFT);
    fixedCLSummary.PrintHeader();
    fixedCLSummary << "Delta CL / Delta AoA" << config->GetdCLDAlpha();
    fixedCLSummary << "Delta CD / Delta CL" << config->GetdCDDCL();
    if (nDim == 3) {
      fixedCLSummary << "Delta CMx / Delta CL" << config->GetdCMxDCL();
      fixedCLSummary << "Delta CMy / Delta CL" << config->GetdCMyDCL();
    }
    fixedCLSummary << "Delta CMz / Delta CL" << config->GetdCMzDCL();
    fixedCLSummary.PrintFooter();
    curInnerIter = lastInnerIter;
    WriteMetaData(config);
    curInnerIter = config->GetInnerIter();
  }
}

void CFlowOutput::AddTurboOutput(unsigned short nZone) {
  // Adds zone turboperformance history variables
  for (unsigned short iZone = 0; iZone <= nZone - 1; iZone++) {
    const auto tag = std::to_string(iZone + 1);
    AddHistoryOutput("EntropyIn_" + tag, "EntropyIn_" + tag, ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                     "Total pressure loss " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("EntropyOut_" + tag, "EntropyOut_" + tag, ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                     "Kinetic energy loss " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("TotalEntahalpyIn_" + tag, "TotalEntahalpyIn_" + tag, ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                     "Entropy generation " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("TotalEnthalpyOut_" + tag, "TotalEnthalpyOut_" + tag, ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                     "Eulerian work " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("TotalPressureIn_" + tag, "TotPressureIn_" + tag, ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                     "Pressure ratio " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("TotalPressureOut_" + tag, "TotPressureOut_" + tag, ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                     "Flow angle in " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("PressureIn_" + tag, "PressureIn_" + tag, ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                     "Pressure ratio " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("PressureOut_" + tag, "PressureOut_" + tag, ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                     "Flow angle in " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("TotalTemperatureIn_" + tag, "TotTemperatureIn_" + tag, ScreenOutputFormat::SCIENTIFIC,
                     "TURBO_PERF", "Temperature ratio " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("TotalTemperatureOut_" + tag, "TotTemperatureOut_" + tag, ScreenOutputFormat::SCIENTIFIC,
                     "TURBO_PERF", "Flow angle in " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("TemperatureIn_" + tag, "TemperatureIn_" + tag, ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                     "Temperature ratio " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("TemperatureOut_" + tag, "TemperatureOut_" + tag, ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                     "Flow angle in " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("DensityIn_" + tag, "DensityIn_" + tag, ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                     "Flow angle out " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("DensityOut_" + tag, "DensityOut_" + tag, ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                     "Absolute flow angle in " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("NormalVelocityIn_" + tag, "NormalVelocityIn_" + tag, ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                     "Absolute flow angle out " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("NormalVelocityOut_" + tag, "NormalVelocityOut_" + tag, ScreenOutputFormat::SCIENTIFIC,
                     "TURBO_PERF", "Mass flow in " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("TangentialVelocityIn_" + tag, "TangentialVelocityIn_" + tag, ScreenOutputFormat::SCIENTIFIC,
                     "TURBO_PERF", "Mass flow out " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("TangentialVelocityOut_" + tag, "TangentialVelocityOut_" + tag, ScreenOutputFormat::SCIENTIFIC,
                     "TURBO_PERF", "Mach in " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("MassFlowIn_" + tag, "MassFlowIn_" + tag, ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                     "Mach out " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("MassFlowOut_" + tag, "MassFlowOut_" + tag, ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                     "Total efficiency " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("MachIn_" + tag, "MachIn_" + tag, ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                     "Total-to-Static efficiency " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("MachOut_" + tag, "MachOut_" + tag, ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                     "Total-to-Static efficiency " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("AbsFlowAngleIn_" + tag, "AbsFlowAngleIn_" + tag, ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                     "Absolute flow angle in " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("AbsFlowAngleOut_" + tag, "AbsFlowAngleOut_" + tag, ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                     "Absolute flow angle out " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("RelFlowAngleIn_" + tag, "RelFlowAngleIn_" + tag, ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                     "Relative flow angle in " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("RelFlowAngleOut_" + tag, "RelFlowAngleOut_" + tag, ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                     "Relative flow angle out " + tag, HistoryFieldType::DEFAULT);
    AddHistoryOutput("KineticEnergyLoss_" + tag, "KELC_" + tag, ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                     "Blade Kinetic Energy Loss Coefficient", HistoryFieldType::DEFAULT);
    AddHistoryOutput("TotPressureLoss_" + tag, "TPLC_" + tag, ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                     "Blade Pressure Loss Coefficient", HistoryFieldType::DEFAULT);
  }
  // Adds turbomachinery machine performance variables
  AddHistoryOutput("EntropyGeneration", "EntropyGen", ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                   "Machine entropy generation", HistoryFieldType::DEFAULT);
  AddHistoryOutput("EulerianWork", "EulerianWork", ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                   "Machine Eulerian work", HistoryFieldType::DEFAULT);
  AddHistoryOutput("TotalStaticEfficiency", "TotStaticEff", ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                   "Machine total-to-static efficiency", HistoryFieldType::DEFAULT);
  AddHistoryOutput("TotalTotalEfficiency", "TotTotEff", ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                   "Machine total-to-total efficiency", HistoryFieldType::DEFAULT);
  AddHistoryOutput("PressureRatioTS", "PRTS", ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                   "Machine total-to-static pressure ratio", HistoryFieldType::DEFAULT);
  AddHistoryOutput("PressureRatioTT", "PRTT", ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                   "Machine total-to-toal pressure ratio", HistoryFieldType::DEFAULT);
  AddHistoryOutput("KineticEnergyLoss_Stage", "KELC_all", ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                   "Machine Kinetic Energy Loss Coefficient", HistoryFieldType::DEFAULT);
  AddHistoryOutput("TotPressureLoss_Stage", "TPLC_all", ScreenOutputFormat::SCIENTIFIC, "TURBO_PERF",
                   "Machine Pressure Loss Coefficient", HistoryFieldType::DEFAULT);
}
