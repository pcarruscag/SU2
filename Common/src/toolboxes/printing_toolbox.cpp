/*!
 * \file printing_toolbox.cpp
 * \brief Printing tools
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

#include <stdexcept>
#include <iomanip>
#include "../../include/toolboxes/printing_toolbox.hpp"

PrintingToolbox::CTablePrinter::CTablePrinter(std::ostream* output, const std::string& valSeparator) {
  outStream = output;
  i = 0;
  j = 0;
  separator = valSeparator;
  tableWidth = 0;
  printHeaderBottomLine = true;
  printHeaderTopLine = true;
  align = RIGHT;
  innerSeparator = valSeparator;
  precision = 6;
}

int PrintingToolbox::CTablePrinter::GetNumColumns() const { return (int)columnHeaders.size(); }

int PrintingToolbox::CTablePrinter::GetTableWidth() const { return tableWidth; }

void PrintingToolbox::CTablePrinter::SetSeparator(const std::string& valSeparator) { separator = valSeparator; }

void PrintingToolbox::CTablePrinter::SetInnerSeparator(const std::string& valInnerSeparator) {
  innerSeparator = valInnerSeparator;
}

void PrintingToolbox::CTablePrinter::SetPrintHeaderBottomLine(bool print) { printHeaderBottomLine = print; }

void PrintingToolbox::CTablePrinter::SetPrintHeaderTopLine(bool print) { printHeaderTopLine = print; }

void PrintingToolbox::CTablePrinter::SetAlign(int valAlign) { align = valAlign; }

void PrintingToolbox::CTablePrinter::SetPrecision(int valPrecision) {
  precision = valPrecision;
  outStream->precision(precision);
}

void PrintingToolbox::CTablePrinter::AddColumn(const std::string& headerName, int columnWidth) {
  if (columnWidth < 4) {
    throw std::invalid_argument("Column size has to be >= 4");
  }

  columnHeaders.push_back(headerName);
  columnWidths.push_back(columnWidth);
  tableWidth += columnWidth + separator.size();  // for the separator
}

void PrintingToolbox::CTablePrinter::PrintHorizontalLine() {
  *outStream << "+";  // the left bar

  for (int valI = 0; valI < tableWidth - 1; ++valI) *outStream << "-";

  *outStream << "+";  // the right bar
  *outStream << "\n";
}

void PrintingToolbox::CTablePrinter::PrintHeader() {
  if (printHeaderTopLine) PrintHorizontalLine();
  *outStream << separator;
  int indent = 0;
  for (int valI = 0; valI < GetNumColumns(); ++valI) {
    std::stringstream ss;

    ss << columnHeaders.at(valI).substr(0, columnWidths.at(valI));

    indent = 0;

    if (align == LEFT)
      *outStream << std::left;
    else if (align == RIGHT)
      *outStream << std::right;
    else if (align == CENTER) {
      *outStream << std::right;
      indent = (int)(columnWidths.at(valI) - ss.str().size()) / 2;
    }

    *outStream << std::setw(columnWidths.at(valI) - indent) << columnHeaders.at(valI).substr(0, columnWidths.at(valI));
    if (valI != GetNumColumns() - 1) {
      *outStream << std::setw(indent + (int)innerSeparator.size()) << innerSeparator;
    }
  }

  *outStream << std::setw((int)separator.size() + indent) << separator;
  *outStream << "\n";
  if (printHeaderBottomLine) {
    PrintHorizontalLine();
  }
}

void PrintingToolbox::CTablePrinter::PrintFooter() { PrintHorizontalLine(); }
