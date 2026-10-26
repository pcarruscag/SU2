/*!
 * \file printing_toolbox.hpp
 * \brief Header file for the printing toolbox.
 * \author T. Albring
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

#include <iostream>
#include <iomanip>
#include <cstdint>
#include <vector>
#include <string>
#include <sstream>
#include <cmath>
#include <algorithm>
#include "../basic_types/datatype_structure.hpp"

namespace PrintingToolbox {

/*!
 * \class CTablePrinter
 * \brief Class for writing output in a table.
 *
 * For example the output
 *
 * +-------------------------------------------+
 * |  MG Level| Presmooth|PostSmooth|CorrectSmo|
 * +-------------------------------------------+
 * |         0|         1|         0|         0|
 * |         1|         1|         0|         0|
 * |         2|         1|         0|         0|
 * |         3|         1|         0|         0|
 * +-------------------------------------------+
 *
 *
 * can be generated with the code
 *
 * CTablePrinter MGTable(&std::cout);
 * MGTable.AddColumn("MG Level",      10);
 * MGTable.AddColumn("Presmooth",     10);
 * MGTable.AddColumn("PostSmooth",    10);
 * MGTable.AddColumn("CorrectSmooth", 10);
 * MGTable.PrintHeader();
 * for (unsigned short iLevel = 0; iLevel < nMGLevels+1; iLevel++) {
 *   MGTable << iLevel << MG_PreSmooth[iLevel] << MG_PostSmooth[iLevel] << MG_CorrecSmooth[iLevel];
 * }
 * MGTable.PrintFooter();
 *
 *
 * \author T. Albring
 */
class CTablePrinter {
 public:
  CTablePrinter(std::ostream* output, const std::string& separator = "|");

  enum Alignment { CENTER, LEFT, RIGHT };

  /*!
   * \brief Get number of columns of the table
   * \return Number of columns.
   */
  int GetNumColumns() const;

  /*!
   * \brief Get total width of the table.
   * \return Total width of the table.
   */
  int GetTableWidth() const;

  /*!
   * \brief Set the separator between columns (outer decoration)
   * \param[in] separator - The separation character.
   */
  void SetSeparator(const std::string& separator);

  /*!
   * \brief Set the separator between columns (inner decoration)
   * \param[in] separator - The separation character.
   */
  void SetInnerSeparator(const std::string& innerSeparator);

  /*!
   * \brief Set the alignment of the table entries (CENTER only works for the header at the moment).
   * \param[in] align - The alignment (CENTER, LEFT, RIGHT).
   */
  void SetAlign(int align);

  /*!
   * \brief Set whether to print the line at the bottom of the table.
   * \param[in] print - If TRUE, the bottom line is printed.
   */
  void SetPrintHeaderBottomLine(bool print);

  /*!
   * \brief Set whether to print the line at the top of the table.
   * \param[in] print - If TRUE, the top line is printed.
   */
  void SetPrintHeaderTopLine(bool print);

  /*!
   * \brief Add a column to the table by specifiying the header name and the width.
   * \param[in] headerName - The name printed in the header.
   * \param[in] columnWidth - The width of the column.
   */
  void AddColumn(const std::string& headerName, int columnWidth);

  /*!
   * \brief Print the header.
   */
  void PrintHeader();

  /*!
   * \brief Print the footer.
   */
  void PrintFooter();

  /*!
   * \brief Set the floating point precision.
   */
  void SetPrecision(int precision);

  template <typename T>
  CTablePrinter& operator<<(T input) {
    int indent = 0;

    /* --- Set the left separator --- */
    if (j == 0) *outStream << separator;

    /* --- Determine and set the current alignment in the stream --- */
    if (align == LEFT)
      *outStream << std::left;
    else if (align == RIGHT || align == CENTER)
      *outStream << std::right;

    /*--- Print the current column value to the stream --- */
    *outStream << std::setw(columnWidths.at(j) - indent) << std::setprecision(precision) << input;

    /*--- Reset the column counter and if it is the last column,
     * add also a line break ---*/
    if (j == GetNumColumns() - 1) {
      *outStream << std::setw(indent + 1 + (int)separator.size()) << separator + "\n";
      i = i + 1;
      j = 0;
    } else {
      *outStream << std::setw(indent + (int)innerSeparator.size()) << innerSeparator;
      j = j + 1;
    }

    return *this;
  }

 private:
  /*!
   * \brief Print a horizontal line.
   */
  void PrintHorizontalLine();

  std::ostream* outStream;                /*< \brief The output stream. */
  std::vector<std::string> columnHeaders; /*< \brief Vector of column header names. */
  std::vector<int> columnWidths;          /*< \brief Vector of column widths. */
  std::string separator;                  /*< \brief Column separator char. */
  std::string innerSeparator;             /*< \brief Inner column separator char. */

  int precision; /*< \brief Floating point precision */

  int i; /*< \brief Index of the current row. */
  int j; /*< \brief Index of the current column. */

  int tableWidth;            /*< \brief The total width of the table. */
  int align;                 /*< \brief The current alignment. */
  bool printHeaderTopLine,   /*< \brief Printing the header top line. */
      printHeaderBottomLine; /*< \brief Printing the header bottom line. */
};

inline void PrintScreenFixed(std::ostream& stream, su2double val, unsigned short fieldWidth) {
  stream.precision(6);
  stream.setf(std::ios::fixed, std::ios::floatfield);
  stream.width(fieldWidth);
  stream << std::right << val;
  stream.unsetf(std::ios::fixed);
}

inline void PrintScreenScientific(std::ostream& stream, su2double val, unsigned short fieldWidth) {
  stream.precision(4);
  stream.setf(std::ios::scientific, std::ios::floatfield);
  stream.width(fieldWidth);
  stream << std::right << val;
  stream.unsetf(std::ios::scientific);
}

inline void PrintScreenInteger(std::ostream& stream, unsigned long val, unsigned short fieldWidth) {
  stream.width(fieldWidth);
  stream << std::right << val;
}

inline void PrintScreenPercent(std::ostream& stream, su2double val, unsigned short fieldWidth) {
  stream.precision(2);
  stream.setf(std::ios::fixed, std::ios::floatfield);
  stream.width(fieldWidth - 1);
  stream << std::right << val << "%";
  stream.unsetf(std::ios::fixed);
}

inline std::vector<std::string> Split(const std::string& s, char delimiter) {
  std::vector<std::string> tokens;
  std::string token;
  std::istringstream tokenStream(s);
  while (std::getline(tokenStream, token, delimiter)) {
    tokens.push_back(token);
  }
  return tokens;
}

inline int stoi(const std::string s) {
  std::istringstream ss(s);
  int number;
  ss >> number;
  return number;
}

inline su2double stod(const std::string s) {
  std::istringstream ss(s);
  su2double number;
  ss >> number;
  return number;
}

inline std::string to_string(const su2double number) {
  std::stringstream ss;

  ss << number;

  return ss.str();
}

const static char* ws = " \t\n\r\f\v";

// trim from end of string (right)
inline std::string& Rtrim(std::string& s, const char* t = ws) {
  s.erase(s.find_last_not_of(t) + 1);
  return s;
}

// trim from beginning of string (left)
inline std::string& Ltrim(std::string& s, const char* t = ws) {
  s.erase(0, s.find_first_not_of(t));
  return s;
}

// trim from both ends of string (right then left)
inline std::string& Trim(std::string& s, const char* t = ws) { return Ltrim(Rtrim(s, t), t); }

/*!
 * \brief utility function for converting strings to uppercase
 * \param[in,out] str - string we want to convert
 */
inline void StringToUpperCase(std::string& str) { std::transform(str.begin(), str.end(), str.begin(), ::toupper); }

/*!
 * \brief utility function for converting strings to uppercase
 * \param[in] str - string we want a copy of converted to uppercase
 * \return a copy of str in uppercase
 */
inline std::string StringToUpperCase(const std::string& str) {
  std::string uppStr(str);
  std::transform(uppStr.begin(), uppStr.end(), uppStr.begin(), ::toupper);
  return uppStr;
}

/*!
 * \brief Trim an extension from a name.
 * \param[in] - extension we want to remove.
 * \param[in,out] - string we want to trim.
 */
inline void TrimExtension(const std::string& ext, std::string& name) {
  const auto extIndex = name.rfind(ext);
  if (extIndex != std::string::npos && extIndex + ext.size() == name.size()) {
    name.resize(extIndex);
  }
}

}  // namespace PrintingToolbox
