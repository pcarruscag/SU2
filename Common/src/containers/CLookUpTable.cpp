/*!
 * \file CLookupTable.cpp
 * \brief tabulation of fluid properties
 * \author D. Mayer, T. Economon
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

#include <utility>

#include "../../../Common/include/containers/CLookUpTable.hpp"

#include "../../../Common/include/linear_algebra/blas_structure.hpp"
#include "../../../Common/include/toolboxes/CSquareMatrixCM.hpp"

using namespace std;

CLookUpTable::CLookUpTable(const string& varFileNameLut, string nameCV1In, string nameCV2In)
    : fileNameLut{varFileNameLut}, nameCV1{std::move(nameCV1In)}, nameCV2{std::move(nameCV2In)} {
  rank = SU2_MPI::GetRank();

  LoadTableRaw(varFileNameLut);

  /* Store indices of controlling variables. */
  idxCV1 = GetIndexOfVar(nameCV1);
  idxCV2 = GetIndexOfVar(nameCV2);

  FindTableLimits(nameCV1, nameCV2);

  if (rank == MASTER_NODE) cout << "Detecting all unique edges and setting edge to triangle connectivity ..." << endl;

  IdentifyUniqueEdges();

  if (rank == MASTER_NODE) cout << " done." << endl;

  PrintTableInfo();

  /* Add additional variable index which will always result in zero when looked up. */
  idxNull = namesVar.size();

  if (rank == MASTER_NODE) switch (tableDim) {
      case 2:
        cout << "Building a trapezoidal map for the (" + nameCV1 + ", " + nameCV2 + ") space ..." << endl;
        break;
      case 3:
        cout << "Building trapezoidal map stack for the (" + nameCV1 + ", " + nameCV2 + ") space ..." << endl;
        break;
      default:
        break;
    }

  trapMapXY.resize(nTableLevels);
  su2double startTime = SU2_MPI::Wtime();
  double tmapMemoryFootprint = 0;

  for (auto iLevel = 0ul; iLevel < nTableLevels; iLevel++) {
    const auto nPts = nPoints[iLevel];
    const auto nTris = nTriangles[iLevel];

    std::vector<su2double> xCoords(nPts);
    std::vector<su2double> yCoords(nPts);
    for (auto iPoint = 0ul; iPoint < nPts; ++iPoint) {
      xCoords[iPoint] = tableData[iLevel][idxCV1][iPoint];
      yCoords[iPoint] = tableData[iLevel][idxCV2][iPoint];
    }

    std::vector<unsigned long> triConn(3 * nTris);
    for (auto iTri = 0ul; iTri < nTris; ++iTri) {
      triConn[3 * iTri + 0] = triangles[iLevel][iTri][0];
      triConn[3 * iTri + 1] = triangles[iLevel][iTri][1];
      triConn[3 * iTri + 2] = triangles[iLevel][iTri][2];
    }

    if (!trapMapXY[iLevel].Build(nPts, nTris, xCoords.data(), yCoords.data(), triConn.data()))
      SU2_MPI::Error(
          "Construction of trapezoidal map failed for level " + std::to_string(iLevel) + " of table " + fileNameLut,
          CURRENT_FUNCTION);
    tmapMemoryFootprint += trapMapXY[iLevel].GetMemoryFootprint();
  }
  su2double stopTime = SU2_MPI::Wtime();

  if (rank == MASTER_NODE) {
    cout << "Construction of trapezoidal map took " << stopTime - startTime << " seconds\n";
    cout << "Trapezoidal map memory footprint: " << tmapMemoryFootprint << " MB\n";
    cout << "Table data memory footprint: " << memoryFootprintData << " MB\n" << endl;
  }

  ComputeInterpCoeffs();

  if (rank == MASTER_NODE) cout << "LUT fluid model ready for use" << endl;
}

void CLookUpTable::LoadTableRaw(const string& varFileNameLut) {
  CFileReaderLUT fileReader;

  if (rank == MASTER_NODE) cout << "Loading lookup table, filename = " << varFileNameLut << " ..." << endl;

  fileReader.ReadRawLUT(varFileNameLut);
  tableDim = fileReader.GetTableDim();
  nTableLevels = fileReader.GetNLevels();

  nPoints.resize(nTableLevels);
  nTriangles.resize(nTableLevels);
  nHullPoints.resize(nTableLevels);
  tableData.resize(nTableLevels);
  hull.resize(nTableLevels);
  triangles.resize(nTableLevels);
  interpMatInvXY.resize(nTableLevels);
  edges.resize(nTableLevels);
  edgeToTriangle.resize(nTableLevels);

  for (unsigned long iLevel = 0; iLevel < nTableLevels; iLevel++) {
    nPoints[iLevel] = fileReader.GetNPoints(iLevel);
    nTriangles[iLevel] = fileReader.GetNTriangles(iLevel);
    nHullPoints[iLevel] = fileReader.GetNHullPoints(iLevel);
    tableData[iLevel] = fileReader.GetTableData(iLevel);
    triangles[iLevel] = fileReader.GetTriangles(iLevel);
    hull[iLevel] = fileReader.GetHull(iLevel);
    memoryFootprintData += nPoints[iLevel] * sizeof(su2double);
  }
  memoryFootprintData /= 1e6;

  nVariables = fileReader.GetNVariables();
  versionLut = fileReader.GetVersionLUT();
  versionReader = fileReader.GetVersionReader();
  namesVar = fileReader.GetNamesVar();

  if (tableDim == 3) {
    zValuesLevels.resize(nTableLevels);
    for (unsigned long iLevel = 0; iLevel < nTableLevels; iLevel++) {
      zValuesLevels[iLevel] = fileReader.GetTableLevel(iLevel);
    }
  }
  if (rank == MASTER_NODE) cout << " done." << endl;
}

void CLookUpTable::FindTableLimits(const string& nameCv1, const string& nameCv2) {
  limitsTableX.resize(nTableLevels);
  limitsTableY.resize(nTableLevels);

  /* we find the lowest and highest value of y and x in the table */
  for (auto iLevel = 0u; iLevel < nTableLevels; iLevel++) {
    limitsTableY[iLevel] =
        minmax_element(tableData[iLevel][idxCV2], tableData[iLevel][idxCV2] + tableData[iLevel].cols());
    limitsTableX[iLevel] =
        minmax_element(tableData[iLevel][idxCV1], tableData[iLevel][idxCV1] + tableData[iLevel].cols());
  }

  if (tableDim == 3) {
    limitsTableZ = minmax_element(zValuesLevels.data(), zValuesLevels.data() + zValuesLevels.size());
  }
}

void CLookUpTable::PrintTableInfo() {
  if (rank == MASTER_NODE) {
    cout << setfill(' ');
    cout << endl;
    cout << "+------------------------------------------------------------------+\n";
    cout << "|                     Look-Up-Table (LUT) info                     |\n";
    cout << "+------------------------------------------------------------------+" << endl;
    cout << "| File name:" << setw(54) << right << fileNameLut << " |" << endl;
    cout << "| Table version:" << setw(50) << right << versionLut << " |" << endl;
    cout << "| Table reader version:" << setw(43) << right << versionReader << " |" << endl;
    cout << "| Table dimension:" << setw(48) << right << tableDim << " |" << endl;
    cout << "| Number of variables:" << setw(44) << right << nVariables << " |" << endl;

    su2double nPointsAv = 0, nTriaAv = 0, nEdgesAv = 0, minX = 1 / EPS, maxX = -1 / EPS, minY = 1 / EPS,
              maxY = -1 / EPS;
    for (auto iLevel = 0ul; iLevel < nTableLevels; iLevel++) {
      nPointsAv += nPoints[iLevel] / nTableLevels;
      nTriaAv += nTriangles[iLevel] / nTableLevels;
      nEdgesAv += edges[iLevel].size() / nTableLevels;
      minX = min(minX, *limitsTableX[iLevel].first);
      minY = min(minY, *limitsTableY[iLevel].first);
      maxX = max(maxX, *limitsTableX[iLevel].second);
      maxY = max(maxY, *limitsTableY[iLevel].second);
    }
    switch (tableDim) {
      case 2:
        cout << "| Number of points:" << setw(47) << right << nPointsAv << " |" << endl;
        cout << "| Number of triangles:" << setw(44) << right << nTriaAv << " |" << endl;
        cout << "| Number of edges:" << setw(48) << right << nEdgesAv << " |" << endl;
        cout << "+------------------------------------------------------------------+" << endl;
        cout << "| Minimum Y:" << setw(54) << right << minY << " |" << endl;
        cout << "| Maximum Y:" << setw(54) << right << maxY << " |" << endl;
        cout << "| Minimum X:" << setw(54) << right << minX << " |" << endl;
        cout << "| Maximum X:" << setw(54) << right << maxX << " |" << endl;
        cout << "+------------------------------------------------------------------+" << endl;
        cout << "| Variable names:                                                  |" << endl;
        cout << "|                                                                  |" << endl;

        for (auto iVar = 0u; iVar < namesVar.size(); iVar++)
          cout << "| " << right << setw(3) << iVar << ": " << left << setw(59) << namesVar[iVar] << " |" << endl;

        cout << "+------------------------------------------------------------------+" << endl;

        cout << endl;
        break;
      case 3:

        cout << "| Number of table levels:" << setw(41) << right << nTableLevels << " |" << endl;
        cout << "| Average number of points:" << setw(39) << right << floor(nPointsAv) << " |" << endl;
        cout << "| Average number of triangles:" << setw(36) << right << floor(nTriaAv) << " |" << endl;
        cout << "| Average number of edges:" << setw(40) << right << floor(nEdgesAv) << " |" << endl;
        cout << "+------------------------------------------------------------------+" << endl;
        cout << "| Minimum Z:" << setw(54) << right << *limitsTableZ.first << " |" << endl;
        cout << "| Maximum Z:" << setw(54) << right << *limitsTableZ.second << " |" << endl;
        cout << "| Minimum Y:" << setw(54) << right << minY << " |" << endl;
        cout << "| Maximum Y:" << setw(54) << right << maxY << " |" << endl;
        cout << "| Minimum X:" << setw(54) << right << minX << " |" << endl;
        cout << "| Maximum X:" << setw(54) << right << maxX << " |" << endl;
        cout << "+------------------------------------------------------------------+" << endl;
        cout << "| Variable names:                                                  |" << endl;
        cout << "|                                                                  |" << endl;

        for (auto iVar = 0u; iVar < namesVar.size(); iVar++)
          cout << "| " << right << setw(3) << iVar << ": " << left << setw(59) << namesVar[iVar] << " |" << endl;

        cout << "+------------------------------------------------------------------+" << endl;
        break;
      default:
        break;
    }
  }
}

void CLookUpTable::IdentifyUniqueEdges() {
  for (auto iLevel = 0u; iLevel < nTableLevels; iLevel++) {
    /* loop through elements and store the vector of element IDs (neighbors)
       for each of the points in the table */

    vector<vector<unsigned long> > neighborElemsOfPoint;

    neighborElemsOfPoint.resize(nPoints[iLevel]);
    for (auto iElem = 0u; iElem < nTriangles[iLevel]; iElem++) {
      /* loop over 3 points per triangle */
      for (auto iPoint = 0u; iPoint < N_POINTS_TRIANGLE; iPoint++) {
        /* get the global ID of the current point */
        const auto globalIndex = triangles[iLevel][iElem][iPoint];

        /* add the current element ID to the neighbor list for this point */
        neighborElemsOfPoint[globalIndex].push_back(iElem);
      }
    }

    /* remove duplicates from the neighboring element lists*/
    vector<unsigned long>::iterator vecIt;
    for (auto iPoint = 0u; iPoint < nPoints[iLevel]; iPoint++) {
      /* sort neighboring elements for each point */
      sort(neighborElemsOfPoint[iPoint].begin(), neighborElemsOfPoint[iPoint].end());

      /* uniquify list of neighboring elements */
      vecIt = unique(neighborElemsOfPoint[iPoint].begin(), neighborElemsOfPoint[iPoint].end());

      /* adjust size of vector */
      neighborElemsOfPoint[iPoint].resize(vecIt - neighborElemsOfPoint[iPoint].begin());
    }

    /* loop through all neighboring elements of each point and store
       the point IDs that are neighboring points */
    vector<vector<unsigned long> > neighborPointsOfPoint;
    neighborPointsOfPoint.resize(nPoints[iLevel]);
    for (auto iPoint = 0u; iPoint < nPoints[iLevel]; iPoint++) {
      for (auto iElem = 0u; iElem < neighborElemsOfPoint[iPoint].size(); iElem++) {
        /* loop over element points */
        for (auto jPoint = 0u; jPoint < N_POINTS_TRIANGLE; jPoint++) {
          /* get the global ID of the current point */
          const auto globalIndex = triangles[iLevel][neighborElemsOfPoint[iPoint][iElem]][jPoint];

          /* add the current element ID to the neighbor list for this point */
          if (globalIndex != iPoint) neighborPointsOfPoint[iPoint].push_back(globalIndex);
        }
      }
    }

    /* remove duplicates from the neighboring points lists */
    for (auto iPoint = 0u; iPoint < nPoints[iLevel]; iPoint++) {
      /* sort neighboring points for each point */
      sort(neighborPointsOfPoint[iPoint].begin(), neighborPointsOfPoint[iPoint].end());

      /* uniquify list of neighboring elements */
      vecIt = unique(neighborPointsOfPoint[iPoint].begin(), neighborPointsOfPoint[iPoint].end());

      /* adjust size of vector */
      neighborPointsOfPoint[iPoint].resize(vecIt - neighborPointsOfPoint[iPoint].begin());
    }

    /* loop through our point neighbors and fill the vector of the unique
       point pairs making up each edge in the grid. We impose a requirement
       that the smaller global index is in the first position and the larger
       is in the second to make for a unique set, so there's no need to
       remove duplicates. */
    for (auto iPoint = 0u; iPoint < nPoints[iLevel]; iPoint++) {
      for (auto jPoint = 0u; jPoint < neighborPointsOfPoint[iPoint].size(); jPoint++) {
        /* Store the neighbor index more clearly. */
        const auto globalIndex = neighborPointsOfPoint[iPoint][jPoint];

        /* Store the edge so that the lower index of the pair is always first. */
        if (iPoint < globalIndex) {
          std::array<unsigned long, 2> edge;
          edge[0] = iPoint;
          edge[1] = globalIndex;
          edges[iLevel].push_back(edge);
        }
      }
    }

    /* Loop over our edges data structure. For the first point in each
     pair, loop through the neighboring elements and store the two
     elements that contain the second point in the edge ('left' and 'right' of the edge). */
    edgeToTriangle[iLevel].resize(edges[iLevel].size());
    for (auto iEdge = 0u; iEdge < edges[iLevel].size(); iEdge++) {
      /* Store the two points of the edge more clearly. */
      const auto iPoint = edges[iLevel][iEdge][0];
      const auto jPoint = edges[iLevel][iEdge][1];

      /* Loop over all neighboring elements to iPoint. */
      for (auto iElem = 0u; iElem < neighborElemsOfPoint[iPoint].size(); iElem++) {
        /* loop over 3 points per triangle */
        for (auto kPoint = 0u; kPoint < N_POINTS_TRIANGLE; kPoint++) {
          /* Get the global ID of the current point. */
          const auto globalIndex = triangles[iLevel][neighborElemsOfPoint[iPoint][iElem]][kPoint];

          /* Add the current element ID to the neighbor list for this point. */
          if (globalIndex == jPoint) edgeToTriangle[iLevel][iEdge].push_back(neighborElemsOfPoint[iPoint][iElem]);
        }
      }
    }
  }
}

void CLookUpTable::ComputeInterpCoeffs() {
  for (auto iLevel = 0ul; iLevel < nTableLevels; iLevel++) {
    /* build KD tree for y, x space */

    std::array<unsigned long, 3> nextTriangle;

    const su2double* valCV1 = tableData[iLevel][idxCV1];
    const su2double* valCV2 = tableData[iLevel][idxCV2];

    /* calculate weights for each triangle (basically a distance function) and
     * build inverse interpolation matrices */
    interpMatInvXY[iLevel].resize(nTriangles[iLevel]);
    for (auto iTriangle = 0u; iTriangle < nTriangles[iLevel]; iTriangle++) {
      for (auto p = 0u; p < N_POINTS_TRIANGLE; p++) {
        nextTriangle[p] = triangles[iLevel][iTriangle][p];
      }

      su2activematrix xInterpMatInv(N_POINTS_TRIANGLE, N_POINTS_TRIANGLE);
      GetInterpMatInv(valCV1, valCV2, nextTriangle, xInterpMatInv);
      interpMatInvXY[iLevel][iTriangle] = xInterpMatInv;
    }
  }
}

void CLookUpTable::GetInterpMatInv(const su2double* vecX, const su2double* vecY, std::array<unsigned long, 3>& pointIds,
                                   su2activematrix& interpMatInv) {
  CSquareMatrixCM globalM(N_POINTS_TRIANGLE);

  /* setup LHM matrix for the interpolation */
  for (auto iVertex = 0u; iVertex < N_POINTS_TRIANGLE; iVertex++) {
    su2double x = vecX[pointIds[iVertex]];
    su2double y = vecY[pointIds[iVertex]];

    globalM(iVertex, 0) = SU2_TYPE::GetValue(1.0);
    globalM(iVertex, 1) = SU2_TYPE::GetValue(x);
    globalM(iVertex, 2) = SU2_TYPE::GetValue(y);
  }

  globalM.Invert();
  globalM.Transpose();

  for (auto i = 0u; i < N_POINTS_TRIANGLE; i++) {
    for (auto j = 0u; j < N_POINTS_TRIANGLE; j++) {
      interpMatInv[i][j] = globalM(i, j);
    }
  }
}

std::pair<unsigned long, unsigned long> CLookUpTable::FindInclusionLevels(const su2double cv3) {
  /*--- Find the table levels with constant z-values directly below and above the query value cv3 ---*/

  su2double valZ = cv3;
  unsigned long iUp{0}, iLow{0};
  /* Check if cv3 lies outside table bounds */
  if (valZ < zValuesLevels.front()) {
    valZ = zValuesLevels.front();
    return make_pair(iLow, iUp);
  }
  if (valZ > zValuesLevels.back()) {
    valZ = zValuesLevels.back();
    iLow = nTableLevels - 1;
    iUp = nTableLevels - 1;
    return make_pair(iLow, iUp);
  }
  std::pair<std::vector<su2double>::iterator, std::vector<su2double>::iterator> bounds;
  bounds = std::equal_range(zValuesLevels.begin(), zValuesLevels.end(), valZ);

  /*--- if upper bound = 0, then use the range [0,1] ---*/
  iUp = max<unsigned long>(1, bounds.first - zValuesLevels.begin());
  iLow = iUp - 1;
  return make_pair(iLow, iUp);
}

bool CLookUpTable::LookUpXYZ(const unsigned long idxVar, su2double* var, const su2double cv1, const su2double cv2,
                             const su2double cv3) {
  vector<unsigned long> vecIdxVar = {idxVar};
  vector<su2double*> vecValVar = {var};
  return LookUpXYZ(vecIdxVar, vecValVar, cv1, cv2, cv3);
}

bool CLookUpTable::LookUpXYZ(const std::vector<unsigned long>& idxVar, std::vector<su2double*>& vars,
                             const su2double cv1, const su2double cv2, const su2double cv3) {
  vector<su2double> varValsOutput;
  varValsOutput.resize(vars.size());
  bool inside = LookUpXYZ(idxVar, varValsOutput, cv1, cv2, cv3);
  for (auto iVar = 0u; iVar < vars.size(); iVar++) *vars[iVar] = varValsOutput[iVar];

  return inside;
}

bool CLookUpTable::LookUpXYZ(const std::vector<unsigned long>& idxVar, std::vector<su2double>& vars,
                             const su2double cv1, const su2double cv2, const su2double cv3) {
  /*--- Perform quasi-3D interpolation for a vector of variables with names val_names_var
        on a query point with coordinates cv1, cv2, and cv3 ---*/

  /* 1: Find table levels directly above and below the query point (the levels that sandwhich cv3) */
  std::pair<unsigned long, unsigned long> inclusionLevels = FindInclusionLevels(cv3);
  bool withinZLimits = (inclusionLevels.first != inclusionLevels.second);

  if (withinZLimits) {
    /* 2: Determine cv1 and cv2 for the inclusion table levels. */
    std::array<std::array<su2double, 2>, 2> lowerUpperCV12 = ComputeNormalizedXY(inclusionLevels, cv1, cv2, cv3);
    su2double valCV1Lower = lowerUpperCV12[0][0], valCV2Lower = lowerUpperCV12[0][1],
              valCV1Upper = lowerUpperCV12[1][0], valCV2Upper = lowerUpperCV12[1][1];

    /* 3: Perform 2D interpolations on upper and lower inclusion levels */
    unsigned long lowerLevel = inclusionLevels.first;
    unsigned long upperLevel = inclusionLevels.second;

    std::vector<su2double> valVarsLower, valVarsUpper;
    valVarsLower.resize(vars.size());
    valVarsUpper.resize(vars.size());
    auto insideLower = LookUpXY(idxVar, valVarsLower, valCV1Lower, valCV2Lower, lowerLevel);
    auto insideUpper = LookUpXY(idxVar, valVarsUpper, valCV1Upper, valCV2Upper, upperLevel);

    /* 4: Perform linear interpolation along the z-direction using the x-y interpolation results
             from upper and lower trapezoidal maps */
    LinearInterpolation(cv3, lowerLevel, upperLevel, valVarsLower, valVarsUpper, vars);

    return (insideUpper && insideLower);
  } else {
    /* Perform single, 2D interpolation when cv3 lies outside table bounds */
    unsigned long boundLevel = inclusionLevels.first;
    LookUpXY(idxVar, vars, cv1, cv2, boundLevel);
    return false;
  }
}

void CLookUpTable::LinearInterpolation(const su2double cv3, const unsigned long lowerLevel,
                                       const unsigned long upperLevel, su2double& lowerValue, su2double& upperValue,
                                       su2double*& varVal) const {
  /* Perform linear interpolation along the z-direction of the table for a single variable */

  /* Retrieve constant z-values of inclusion levels */
  su2double valZLower = zValuesLevels[lowerLevel];
  su2double valZUpper = zValuesLevels[upperLevel];

  /* Compute linear interpolation coefficients */
  su2double factorUpper = (cv3 - valZLower) / (valZUpper - valZLower);
  su2double factorLower = (valZUpper - cv3) / (valZUpper - valZLower);

  /* Perform linear interpolation */
  *varVal = lowerValue * factorLower + upperValue * factorUpper;
}

void CLookUpTable::LinearInterpolation(const su2double cv3, const unsigned long lowerLevel,
                                       const unsigned long upperLevel, std::vector<su2double>& lowerValues,
                                       std::vector<su2double>& upperValues, std::vector<su2double>& varVals) const {
  /* Perform linear interpolation along the z-direction of the table for multiple variables */

  /* Retrieve constant z-values of inclusion levels */
  su2double valZLower = zValuesLevels[lowerLevel];
  su2double valZUpper = zValuesLevels[upperLevel];

  /* Compute linear interpolation coefficients */
  su2double factorUpper = (cv3 - valZLower) / (valZUpper - valZLower);
  su2double factorLower = (valZUpper - cv3) / (valZUpper - valZLower);

  /* Perform linear interpolation */
  for (size_t iVar = 0; iVar < varVals.size(); iVar++) {
    varVals[iVar] = lowerValues[iVar] * factorLower + upperValues[iVar] * factorUpper;
  }
}

std::array<std::array<su2double, 2>, 2> CLookUpTable::ComputeNormalizedXY(
    std::pair<unsigned long, unsigned long>& inclusionLevels, const su2double cv1, const su2double cv2,
    const su2double cv3) {
  /* Determine the values of the controlling variables of the upper and lower table levels corresponding to the
     normalized query point coordinates. */

  unsigned long lowerLevel = inclusionLevels.first;
  unsigned long upperLevel = inclusionLevels.second;

  /* Get the upper and lower limits of the first and second controlling variables on the inclusion levels. */
  su2double xMinLower = *limitsTableX[lowerLevel].first, xMaxLower = *limitsTableX[lowerLevel].second;
  su2double xMinUpper = *limitsTableX[upperLevel].first, xMaxUpper = *limitsTableX[upperLevel].second;
  su2double yMinLower = *limitsTableY[lowerLevel].first, yMaxLower = *limitsTableY[lowerLevel].second;
  su2double yMinUpper = *limitsTableY[upperLevel].first, yMaxUpper = *limitsTableY[upperLevel].second;

  /* Interpolate the table limits to the query point coordinates. */
  su2double xMinQ = xMinLower + (xMinUpper - xMinLower) * (cv3 - zValuesLevels[lowerLevel]) /
                                    (zValuesLevels[upperLevel] - zValuesLevels[lowerLevel] + EPS);
  su2double xMaxQ = xMaxLower + (xMaxUpper - xMaxLower) * (cv3 - zValuesLevels[lowerLevel]) /
                                    (zValuesLevels[upperLevel] - zValuesLevels[lowerLevel] + EPS);
  su2double yMinQ = yMinLower + (yMinUpper - yMinLower) * (cv3 - zValuesLevels[lowerLevel]) /
                                    (zValuesLevels[upperLevel] - zValuesLevels[lowerLevel] + EPS);
  su2double yMaxQ = yMaxLower + (yMaxUpper - yMaxLower) * (cv3 - zValuesLevels[lowerLevel]) /
                                    (zValuesLevels[upperLevel] - zValuesLevels[lowerLevel] + EPS);

  /* Compute the normalized first and second controlling variable values. */
  su2double xNormQ = (cv1 - xMinQ) / (xMaxQ - xMinQ);
  su2double yNormQ = (cv2 - yMinQ) / (yMaxQ - yMinQ);

  /* De-normalize the normalized coordinates for the upper and lower table levels. */
  su2double valCV1Upper = xMinUpper + (xMaxUpper - xMinUpper) * xNormQ;
  su2double valCV2Upper = yMinUpper + (yMaxUpper - yMinUpper) * yNormQ;
  su2double valCV1Lower = xMinLower + (xMaxLower - xMinLower) * xNormQ;
  su2double valCV2Lower = yMinLower + (yMaxLower - yMinLower) * yNormQ;

  /* Store coordinates in output */
  std::array<std::array<su2double, 2>, 2> lowerUpperCVs;
  lowerUpperCVs[0][0] = valCV1Lower;
  lowerUpperCVs[0][1] = valCV2Lower;
  lowerUpperCVs[1][0] = valCV1Upper;
  lowerUpperCVs[1][1] = valCV2Upper;

  return lowerUpperCVs;
}

bool CLookUpTable::LookUpXY(const vector<unsigned long>& idxVar, vector<su2double>& vars, const su2double cv1,
                            const su2double cv2, unsigned long iLevel) {
  unsigned long idTriangle;
  bool inside = FindInclusionTriangle(cv1, cv2, idTriangle, iLevel);

  /* loop over variable names and interpolate / get values */
  if (inside) {
    std::array<su2double, 3> interpCoeffs{0};
    std::array<unsigned long, 3> triangle{0};
    for (auto iVertex = 0u; iVertex < N_POINTS_TRIANGLE; iVertex++)
      triangle[iVertex] = triangles[iLevel][idTriangle][iVertex];

    GetInterpCoeffs(cv1, cv2, interpMatInvXY[iLevel][idTriangle], interpCoeffs);

    for (auto iVar = 0u; iVar < idxVar.size(); iVar++) {
      if (idxVar[iVar] == idxNull) {
        vars[iVar] = 0;
      } else {
        su2double interpVar = Interpolate(tableData[iLevel][idxVar[iVar]], triangle, interpCoeffs);
        vars[iVar] = interpVar;
      }
    }
  } else
    InterpolateToNearestNeighbors(cv1, cv2, idxVar, vars, iLevel);

  return inside;
}

bool CLookUpTable::LookUpXY(const unsigned long idxVar, su2double* var, const su2double cv1, const su2double cv2,
                            const unsigned long iLevel) {
  vector<unsigned long> vecIdxVar = {idxVar};
  vector<su2double*> valVars = {var};
  return LookUpXY(vecIdxVar, valVars, cv1, cv2, iLevel);
}

bool CLookUpTable::LookUpXY(const vector<unsigned long>& idxVar, vector<su2double*>& vars, const su2double cv1,
                            const su2double cv2, const unsigned long iLevel) {
  vector<su2double> outputVarVals;
  outputVarVals.resize(vars.size());
  bool inside = LookUpXY(idxVar, outputVarVals, cv1, cv2, iLevel);

  for (auto iVar = 0u; iVar < vars.size(); iVar++) *vars[iVar] = outputVarVals[iVar];

  return inside;
}

bool CLookUpTable::FindInclusionTriangle(const su2double cv1, const su2double cv2, unsigned long& idTriangle,
                                         const unsigned long iLevel) {
  std::array<su2double, 3> baryCoords;
  return trapMapXY[iLevel].FindTriangle(cv1, cv2, idTriangle, baryCoords);
}

void CLookUpTable::GetInterpCoeffs(su2double cv1, su2double cv2, const su2activematrix& interpMatInv,
                                   std::array<su2double, N_POINTS_TRIANGLE>& interpCoeffs) const {
  std::array<su2double, N_POINTS_TRIANGLE> queryVector = {1, cv1, cv2};

  su2double d;
  for (auto i = 0u; i < N_POINTS_TRIANGLE; i++) {
    d = 0;
    for (auto j = 0u; j < N_POINTS_TRIANGLE; j++) {
      d = d + interpMatInv[i][j] * queryVector[j];
    }
    interpCoeffs[i] = d;
  }
}

su2double CLookUpTable::Interpolate(const su2double* samples, std::array<unsigned long, 3>& triangle,
                                    std::array<su2double, 3>& interpCoeffs) {
  su2double result = 0;
  su2double z = 0;

  for (auto iPoint = 0u; iPoint < N_POINTS_TRIANGLE; iPoint++) {
    z = samples[triangle[iPoint]];
    result += interpCoeffs[iPoint] * z;
  }

  return result;
}

std::pair<unsigned long, unsigned long> CLookUpTable::FindNearestNeighbors(const su2double cv1, const su2double cv2,
                                                                           const unsigned long iLevel) {
  su2double minDistance = 1e99, secondDistance = 1e99;
  su2double normCoeffX = 1. / (*limitsTableX[iLevel].second - *limitsTableX[iLevel].first);
  su2double normCoeffY = 1. / (*limitsTableY[iLevel].second - *limitsTableY[iLevel].first);
  su2double valCV1Norm = cv1 / (*limitsTableX[iLevel].second - *limitsTableX[iLevel].first);
  su2double valCV2Norm = cv2 / (*limitsTableY[iLevel].second - *limitsTableY[iLevel].first);

  const su2double* xTable = tableData[iLevel][idxCV1];
  const su2double* yTable = tableData[iLevel][idxCV2];
  unsigned long iNearest = 0, iSecondNearest = 0;

  for (unsigned long iPoint = 0; iPoint < nHullPoints[iLevel]; ++iPoint) {
    su2double nextXNorm = xTable[hull[iLevel][iPoint]] * normCoeffX;
    su2double nextYNorm = yTable[hull[iLevel][iPoint]] * normCoeffY;

    su2double nextDistance = pow(valCV1Norm - nextXNorm, 2) + pow(valCV2Norm - nextYNorm, 2);

    /* Check if distance to node is lower than current nearest or second nearest node. */
    if (nextDistance < minDistance) {
      secondDistance = minDistance;
      minDistance = nextDistance;

      iSecondNearest = iNearest;
      iNearest = hull[iLevel][iPoint];
    } else if ((nextDistance > minDistance) && (nextDistance < secondDistance)) {
      iSecondNearest = hull[iLevel][iPoint];

      secondDistance = nextDistance;
    }
  }
  return make_pair(iNearest, iSecondNearest);
}

unsigned long CLookUpTable::FindNearestNeighborOnHull(su2double cv1, su2double cv2, unsigned long iLevel) {
  su2double minDistance = 1.e99;
  su2double nextDistance = 1.e99;
  unsigned long neighborId = 0;

  const su2double* xTable = tableData[iLevel][idxCV1];
  const su2double* yTable = tableData[iLevel][idxCV2];

  su2double normCoeffX = 1. / (limitsTableX[iLevel].second - limitsTableX[iLevel].first);
  su2double normCoeffY = 1. / (limitsTableY[iLevel].second - limitsTableY[iLevel].first);
  su2double valCV1Norm = cv1 / (limitsTableX[iLevel].second - limitsTableX[iLevel].first);
  su2double valCV2Norm = cv2 / (limitsTableY[iLevel].second - limitsTableY[iLevel].first);

  for (auto iPoint = 0u; iPoint < nHullPoints[iLevel]; ++iPoint) {
    su2double nextXNorm = xTable[hull[iLevel][iPoint]] * normCoeffX;
    su2double nextYNorm = yTable[hull[iLevel][iPoint]] * normCoeffY;

    nextDistance = sqrt(pow(valCV1Norm - nextXNorm, 2) + pow(valCV2Norm - nextYNorm, 2));

    if (nextDistance < minDistance) {
      minDistance = nextDistance;
      neighborId = hull[iLevel][iPoint];
    }
  }
  return neighborId;
}

void CLookUpTable::InterpolateToNearestNeighbors(const su2double cv1, const su2double cv2,
                                                 const std::vector<unsigned long>& idxVar,
                                                 std::vector<su2double>& varVals, const unsigned long iLevel) {
  /* Interpolate data using distance-weighted averaging on the two nearest table nodes. */

  su2double normCoeffX = 1. / (*limitsTableX[iLevel].second - *limitsTableX[iLevel].first);
  su2double normCoeffY = 1. / (*limitsTableY[iLevel].second - *limitsTableY[iLevel].first);
  su2double valCV1Norm = cv1 / (*limitsTableX[iLevel].second - *limitsTableX[iLevel].first);
  su2double valCV2Norm = cv2 / (*limitsTableY[iLevel].second - *limitsTableY[iLevel].first);

  std::pair<unsigned long, unsigned long> nearestIDs = FindNearestNeighbors(cv1, cv2, iLevel);
  unsigned long iNearest = nearestIDs.first, iSecondNearest = nearestIDs.second;
  su2double xNearest = tableData[iLevel][idxCV1][nearestIDs.first],
            xSecondNearest = tableData[iLevel][idxCV1][nearestIDs.second],
            yNearest = tableData[iLevel][idxCV2][nearestIDs.first],
            ySecondNearest = tableData[iLevel][idxCV2][nearestIDs.second];
  su2double minDistance = pow(valCV1Norm - xNearest * normCoeffX, 2) + pow(valCV2Norm - yNearest * normCoeffY, 2);
  su2double secondDistance =
      pow(valCV1Norm - xSecondNearest * normCoeffX, 2) + pow(valCV2Norm - ySecondNearest * normCoeffY, 2);

  minDistance = sqrt(minDistance);
  secondDistance = sqrt(secondDistance);

  /* Interpolate data using distance-weighted averaging */
  su2double delimiter = (1.0 / minDistance) + (1.0 / secondDistance);
  for (auto iVar = 0u; iVar < varVals.size(); iVar++) {
    if (idxVar[iVar] == idxNull) {
      varVals[iVar] = 0;
    } else {
      su2double dataNearest = tableData[iLevel][idxVar[iVar]][iNearest],
                dataSecondNearest = tableData[iLevel][idxVar[iVar]][iSecondNearest];
      varVals[iVar] = (dataNearest * (1.0 / minDistance) + dataSecondNearest * (1.0 / secondDistance)) / delimiter;
    }
  }
}

void CLookUpTable::InterpolateToNearestNeighbors(const su2double cv1, const su2double cv2,
                                                 const std::vector<std::string>& valNamesVar,
                                                 std::vector<su2double*>& varVals, const unsigned long iLevel) {
  vector<unsigned long> idxVar;
  idxVar.resize(valNamesVar.size());
  for (auto iVar = 0u; iVar < valNamesVar.size(); iVar++) idxVar[iVar] = GetIndexOfVar(valNamesVar[iVar]);
}

void CLookUpTable::InterpolateToNearestNeighbors(const su2double cv1, const su2double cv2,
                                                 const std::vector<unsigned long>& idxVar,
                                                 std::vector<su2double*>& varVals, const unsigned long iLevel) {
  vector<su2double> outputVarVals;
  outputVarVals.resize(varVals.size());
  InterpolateToNearestNeighbors(cv1, cv2, idxVar, outputVarVals, iLevel);
  for (auto iVar = 0u; iVar < varVals.size(); iVar++) *varVals[iVar] = outputVarVals[iVar];
}

void CLookUpTable::InterpolateToNearestNeighbors(const su2double cv1, const su2double cv2, const std::string& nameVar,
                                                 su2double* varVals, const unsigned long iLevel) {
  std::vector<std::string> valNamesVar2 = {nameVar};
  std::vector<su2double*> valNamesVar = {varVals};
  InterpolateToNearestNeighbors(cv1, cv2, valNamesVar2, valNamesVar, iLevel);
}

bool CLookUpTable::CheckForVariables(const std::vector<std::string>& varsToCheck) const {
  for (const string& varToCheck : varsToCheck) {
    if (!std::any_of(namesVar.begin(), namesVar.end(),
                     [varToCheck](const std::string& n) { return varToCheck == n; })) {
      return false;
    };
  }
  return true;
}
