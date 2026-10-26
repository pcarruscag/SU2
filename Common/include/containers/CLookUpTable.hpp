/*!
 * \file CLookupTable.hpp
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

#pragma once

#include <array>
#include <iomanip>
#include <string>
#include <vector>

#include "../../Common/include/option_structure.hpp"
#include "CFileReaderLUT.hpp"
#include "CTrapezoidalMap.hpp"

/*!
 * \brief Look up table.
 * \ingroup LookUpInterp
 */
class CLookUpTable {
 protected:
  int rank; /*!< \brief MPI Rank. */

  std::string fileNameLut, /*!< \brief LUT file name.*/
      versionLut,          /*!< \brief LUT version as specified in LUT file.*/
      versionReader,       /*!< \brief Reader version (should be equal or above LUT version).*/
      nameCV1,             /*!< \brief Name of controlling variable 1.*/
      nameCV2;             /*!< \brief Name of controlling variable 2.*/

  unsigned long idxCV1, /*!< \brief Table variable index of controlling variable 1.*/
      idxCV2,           /*!< \brief Table variable index of controlling variable 2.*/
      idxNull;          /*!< \brief Variable index corresponding to NULL variable. */

  su2vector<unsigned long> nPoints, /*!< \brief Number of data poins per table level.*/
      nTriangles,                   /*!< \brief Number of triangles per table level.*/
      nHullPoints;                  /*!< \brief Number of outer boundary points per table level.*/

  unsigned long nVariables, nTableLevels = 1;

  std::vector<su2double> zValuesLevels; /*!< \brief Constant z-values of each table level.*/

  unsigned short tableDim = 2; /*!< \brief Table dimension.*/
  /*!
   * \brief The lower and upper limits of the z, y and x variable for each table level.
   */
  std::pair<su2double*, su2double*> limitsTableZ;
  su2vector<std::pair<su2double*, su2double*>> limitsTableY, limitsTableX;

  /*! \brief Holds the variable names stored in the table file.
   * Order is in sync with data.
   */
  su2vector<std::string> namesVar;

  /*! \brief
   * Holds all data stored in the table. First index addresses the variable
   * while second index addresses the point.
   */
  su2vector<su2activematrix> tableData;

  double memoryFootprintData = 0; /*!< \brief Memory footprint of the loaded table data. */

  /*! \brief
   * Holds all connectivity data stored in the table for each level. First index
   * addresses the variable while second index addresses the point.
   */
  su2vector<su2matrix<unsigned long>> triangles;

  /*! \brief
   * Edge information for each table level.
   */
  su2vector<std::vector<std::array<unsigned long, 2>>> edges;
  su2vector<su2vector<std::vector<unsigned long>>> edgeToTriangle;

  /*! \brief
   * The hull contains the boundary of the lookup table.
   */
  su2vector<su2vector<unsigned long>> hull;

  /*! \brief
   * Trapezoidal map objects for the table levels.
   */
  su2vector<CTrapezoidalMap> trapMapXY;

  /*! \brief
   * Vector of all the weight factors for the interpolation.
   */
  su2vector<su2vector<su2activematrix>> interpMatInvXY;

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

  /*!
   * \brief Get the pointer to the column data of the table (density, temperature, source terms, ...).
   * \returns Pointer to the column data.
   */
  inline const su2double* GetDataP(const std::string& nameVar, unsigned long iLevel = 0) const {
    return tableData[iLevel][GetIndexOfVar(nameVar)];
  }

  /*!
   * \brief Find the table limits, i.e. the minimum and maximum values of the 2 independent
   * controlling variables. We put the values in the variables.
   * limits_table_x[2] and limit_table_y[2].
   * \param[in] nameCV1 - The string name for the first controlling variable.
   * \param[in] nameCV2 - The string name of the second controlling variable.
   */
  void FindTableLimits(const std::string& nameCV1, const std::string& nameCV2);

  /*!
   * \brief Construct a list of all the edges and a list of the pair of elements left and right of the edge.
   */
  void IdentifyUniqueEdges();

  /*!
   * \brief Read the lookup table from file and store the data.
   * \param[in] fileNameLut - the filename of the lookup table.
   */
  void LoadTableRaw(const std::string& fileNameLut);

  /*!
   * \brief Compute vector of all (inverse) interpolation coefficients "interp_mat_inv_x_y" of all triangles.
   */
  void ComputeInterpCoeffs();

  /*!
   * \brief Compute the inverse matrix for interpolation.
   * \param[in] vecCV1 - Pointer to first coordinate (progress variable).
   * \param[in] vecCV2 - Pointer to second coordinate (enthalpy).
   * \param[in] pointIds - Single triangle data.
   * \param[out] interpMatInv - Inverse matrix for interpolation.
   */
  void GetInterpMatInv(const su2double* vecCV1, const su2double* vecCV2, std::array<unsigned long, 3>& pointIds,
                       su2activematrix& interpMatInv);

  /*!
   * \brief Compute the interpolation coefficients for the triangular interpolation.
   * \param[in] cv1 - Value of first coordinate (progress variable).
   * \param[in] cv2 - Value of second coordinate (enthalpy).
   * \param[in] interpMatInv - Inverse matrix for interpolation.
   * \param[out] interpCoeffs - Interpolation coefficients.
   */
  void GetInterpCoeffs(su2double cv1, su2double cv2, const su2activematrix& interpMatInv,
                       std::array<su2double, 3>& interpCoeffs) const;

  /*!
   * \brief Compute interpolated value of a point P in the triangle.
   * \param[in] samples - Pointer to the variable data.
   * \param[in] triangle - ID to the triangle.
   * \param[in] interpCoeffs - Interpolation coefficients using the point data in P.
   * \returns Resulting value of the interpolation.
   */
  su2double Interpolate(const su2double* samples, std::array<unsigned long, 3>& triangle,
                        std::array<su2double, 3>& interpCoeffs);

  /*!
   * \brief Perform linear interpolation between two table levels for a single variable.
   * \param[in] cv3 - Value of the third controlling variable at the query point.
   * \param[in] lowerLevel - Table level index of the table level directly below the query point.
   * \param[in] upperLevel - Table level index of the table level directly above the query point.
   * \param[in] lowerValue - Result from x-y interpolation on the lower table level.
   * \param[in] upperValue - Result from x-y interpolation on the upper table level.
   * \param[in] val_vars - Pointer to interpolation result.
   */
  void LinearInterpolation(const su2double cv3, const unsigned long lowerLevel, const unsigned long upperLevel,
                           su2double& lowerValue, su2double& upperValue, su2double*& varVals) const;

  /*!
   * \brief Perform linear interpolation between two table levels for a vector of variables.
   * \param[in] cv3 - Value of the third controlling variable at the query point.
   * \param[in] lowerLevel - Table level index of the table level directly below the query point.
   * \param[in] upperLevel - Table level index of the table level directly above the query point.
   * \param[in] lowerValues - Results from x-y interpolation on the lower table level.
   * \param[in] upperValues - Results from x-y interpolation on the upper table level.
   * \param[in] val_vars - Pointer to interpolation results for all interpolation variables.
   */
  void LinearInterpolation(const su2double cv3, const unsigned long lowerLevel, const unsigned long upperLevel,
                           std::vector<su2double>& lowerValues, std::vector<su2double>& upperValues,
                           std::vector<su2double>& varVals) const;

  /*!
   * \brief Find the point on the hull (boundary of the table) that is closest to the point P(val_CV1,val_CV2).
   * \param[in] cv1 - First coordinate of point P(val_CV1,val_CV2) to check.
   * \param[in] cv2 - Second coordinate of point P(val_CV1,val_CV2) to check.
   * \returns Point id of the nearest neighbor on the hull.
   */
  unsigned long FindNearestNeighborOnHull(su2double cv1, su2double cv2, unsigned long iLevel = 0);

  /*!
   * \brief Interpolate data based on distance-weighted averaging on the nearest two table nodes.
   * \param[in] cv1 - First coordinate of point P(val_CV1,val_CV2) to check.
   * \param[in] cv2 - Second coordinate of point P(val_CV1,val_CV2) to check.
   * \param[in] namesVar - Vector of string names of the variables to look up.
   * \param[out] val_vars - Pointer to the vector of stored values of the variables to look up.
   */
  void InterpolateToNearestNeighbors(const su2double cv1, const su2double cv2, const std::vector<std::string>& namesVar,
                                     std::vector<su2double*>& varVals, const unsigned long iLevel = 0);

  /*!
   * \brief Interpolate data based on distance-weighted averaging on the nearest two table nodes.
   * \param[in] cv1 - First coordinate of point P(val_CV1,val_CV2) to check.
   * \param[in] cv2 - Second coordinate of point P(val_CV1,val_CV2) to check.
   * \param[in] idxVar - Vector of table variable indices to be looked up.
   * \param[out] val_vars - Pointer to the vector of stored values of the variables to look up.
   */
  void InterpolateToNearestNeighbors(const su2double cv1, const su2double cv2, const std::vector<unsigned long>& idxVar,
                                     std::vector<su2double>& varVals, const unsigned long iLevel = 0);

  /*!
   * \brief Interpolate data based on distance-weighted averaging on the nearest two table nodes.
   * \param[in] cv1 - First coordinate of point P(val_CV1,val_CV2) to check.
   * \param[in] cv2 - Second coordinate of point P(val_CV1,val_CV2) to check.
   * \param[in] idxVar - Vector of table variable indices to be looked up.
   * \param[out] val_vars - Pointer to the vector of stored values of the variables to look up.
   */
  void InterpolateToNearestNeighbors(const su2double cv1, const su2double cv2, const std::vector<unsigned long>& idxVar,
                                     std::vector<su2double*>& varVals, const unsigned long iLevel = 0);

  /*!
   * \brief Interpolate data based on distance-weighted averaging on the nearest two table nodes for a single variable.
   * \param[in] cv1 - First coordinate of point P(val_CV1,val_CV2) to check.
   * \param[in] cv2 - Second coordinate of point P(val_CV1,val_CV2) to check.
   * \param[in] nameVar - Variable name to look up.
   * \param[out] varVal - Pointer to the to be interpolated variable.
   */
  void InterpolateToNearestNeighbors(const su2double cv1, const su2double cv2, const std::string& nameVar,
                                     su2double* varVal, const unsigned long iLevel = 0);

  /*!
   * \brief Compute the values of the first and second controlling variable based on normalized query coordinates
   * \param[in] inclusionLevels - Pair containing lower(first) and upper(second) table inclusion level indices.
   * \param[in] cv1 - First controlling variable value.
   * \param[in] cv2 - Second controlling variable value.
   * \param[in] cv3 - Third controlling variable value.
   * \returns Array with first and second controlling variable values for the upper and lower table inclusion levels.
   */
  std::array<std::array<su2double, 2>, 2> ComputeNormalizedXY(std::pair<unsigned long, unsigned long>& inclusionLevels,
                                                              const su2double cv1, const su2double cv2,
                                                              const su2double cv3);

  /*!
   * \brief Find the triangle within which the query point (val_CV1, val_CV2) is located.
   * \param[in] cv1 - First controlling variable value.
   * \param[in] cv2 - Second controlling variable value.
   * \param[in] idTriangle - Reference to inclusion triangle index.
   * \param[in] iLevel - Table level index.
   * \returns if query point is within data set.
   */
  bool FindInclusionTriangle(const su2double cv1, const su2double cv2, unsigned long& idTriangle,
                             const unsigned long iLevel = 0);

  /*!
   * \brief Identify the nearest second nearest hull nodes w.r.t. the query point (val_CV1, val_CV2).
   * \param[in] cv1 - First controlling variable value.
   * \param[in] cv2 - Second controlling variable value.
   * \param[in] iLevel - Table level index.
   * \returns pair with nearest node index(first) and second nearest node(second).
   */
  std::pair<unsigned long, unsigned long> FindNearestNeighbors(const su2double cv1, const su2double cv2,
                                                               const unsigned long iLevel = 0);

 public:
  CLookUpTable(const std::string& fileNameLut, std::string nameCV1In, std::string nameCV2In);

  /*!
   * \brief Print information to screen.
   */
  void PrintTableInfo();

  /*!
   * \brief Lookup value of variable stored under idx_var using controlling variable values(val_CV1,val_CV2).
   * \param[in] idxVar - Column index corresponding to look-up data.
   * \param[out] var - The stored value of the variable to look up.
   * \param[in] cv1 - Value of controlling variable 1.
   * \param[in] cv2 - Value of controlling variable 2.
   * \returns whether query is inside (true) or outside (false) data set.
   */
  bool LookUpXY(const unsigned long idxVar, su2double* var, const su2double cv1, const su2double cv2,
                const unsigned long iLevel = 0);

  /*!
   * \brief Lookup the value of the variable stored under idx_var using controlling variable values(val_CV1,val_CV2).
   * \param[in] idxVar - Table data column indices corresponding to look-up variables.
   * \param[out] val_var - The stored value of the variable to look up.
   * \param[in] cv1 - Value of controlling variable 1.
   * \param[in] cv2 - Value of controlling variable 2.
   * \returns whether query is inside (true) or outside (false) data set.
   */
  bool LookUpXY(const std::vector<unsigned long>& idxVar, std::vector<su2double>& vars, const su2double cv1,
                const su2double cv2, const unsigned long iLevel = 0);

  /*!
   * \brief Lookup the values of the variables stored under idx_var using controlling variable values(val_CV1,val_CV2).
   * \param[in] idxVar - Table data column indices corresponding to look-up variables.
   * \param[out] val_var - The stored value of the variable to look up.
   * \param[in] cv1 - Value of controlling variable 1.
   * \param[in] cv2 - Value of controlling variable 2.
   * \returns whether query is inside (true) or outside (false) data set.
   */
  bool LookUpXY(const std::vector<unsigned long>& idxVar, std::vector<su2double*>& vars, const su2double cv1,
                su2double cv2, const unsigned long iLevel = 0);
  /*!
   * \brief Lookup the value of the variable stored under idx_var using controlling variable values(val_CV1,val_CV2,
   * val_CV3). \param[in] val_name_var - String name of the variable to look up. \param[out] var - The stored value
   * of the variable to look up. \param[in] cv1 - Value of controlling variable 1. \param[in] cv2 - Value of
   * controlling variable 2. \param[in] cv3 - Value of controlling variable 3. \returns whether query is inside
   * (true) or outside (false) data set.
   */
  bool LookUpXYZ(const unsigned long idxVar, su2double* var, const su2double cv1, const su2double cv2,
                 const su2double cv3);

  /*!
   * \brief Lookup the values of the variables stored under idx_var using controlling variable values
   * (val_CV1,val_CV2,val_z). \param[in] idxVar - Table variable index to look up. \param[out] val_var - The stored
   * value of the variable to look up. \param[in] cv1 - Value of controlling variable 1. \param[in] cv2 - Value
   * of controlling variable 2. \param[in] cv3 - Value of controlling variable 3. \returns whether query is inside
   * (true) or outside (false) data set.
   */
  bool LookUpXYZ(const std::vector<unsigned long>& idxVar, std::vector<su2double>& vars, const su2double cv1,
                 const su2double cv2, const su2double cv3 = 0);

  /*!
   * \brief Lookup the values of the variables stored under idx_var using controlling variable values
   * (val_CV1,val_CV2,val_z). \param[in] idxVar - Table variable index to look up. \param[out] val_var - The stored
   * value of the variable to look up. \param[in] cv1 - Value of controlling variable 1. \param[in] cv2 - Value
   * of controlling variable 2. \param[in] cv3 - Value of controlling variable 3. \returns whether query is inside
   * (true) or outside (false) data set.
   */
  bool LookUpXYZ(const std::vector<unsigned long>& idxVar, std::vector<su2double*>& vars, const su2double cv1,
                 const su2double cv2, const su2double cv3 = 0);

  /*!
   * \brief Find the table levels with constant z-values directly above and below query val_z.
   * \param[in] cv3 - Value of controlling variable 3.
   * \returns Pair of inclusion level indices (first = lower level index, second = upper level index).
   */
  std::pair<unsigned long, unsigned long> FindInclusionLevels(const su2double cv3);

  /*!
   * \brief Determine the minimum and maximum value of the second controlling variable.
   * \returns Pair of minimum and maximum value of controlling variable 2.
   */
  inline std::pair<su2double*, su2double*> GetTableLimitsY(const unsigned long iLevel = 0) const {
    return limitsTableY[iLevel];
  }

  /*!
   * \brief Determine the minimum and maximum value of the first controlling variable.
   * \returns Pair of minimum and maximum value of controlling variable 1.
   */
  inline std::pair<su2double*, su2double*> GetTableLimitsX(const unsigned long iLevel = 0) const {
    return limitsTableX[iLevel];
  }

  /*!
   * \brief Check whether requested set of variables are included in the table.
   */
  bool CheckForVariables(const std::vector<std::string>& varsToCheck) const;

  /*!
   * \brief Returns the index to the variable in the lookup table.
   * \param[in] nameVar - Variable name for which to retrieve the column index.
   * \returns Table data column index corresponding to variable.
   */
  inline unsigned int GetIndexOfVar(const std::string& nameVar) const {
    int index = find(namesVar.begin(), namesVar.end(), nameVar) - namesVar.begin();
    if (index == int(namesVar.size())) {
      index = -1;
      std::string errorMsg = "Variable '";
      errorMsg.append(nameVar);
      errorMsg.append("' is not in the lookup table.");
      SU2_MPI::Error(errorMsg, CURRENT_FUNCTION);
    }
    return index;
  }

  /*! \brief
   * Returns the table variable index which will always return zero when looked up.
   */
  unsigned long GetNullIndex() const { return idxNull; }
};
