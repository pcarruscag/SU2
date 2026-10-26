/*!
 * \file CParaviewXMLFileWriter.cpp
 * \brief Filewriter class for Paraview binary format.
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

#include "../../../include/output/filewriter/CParaviewXMLFileWriter.hpp"
#include "../../../../Common/include/toolboxes/printing_toolbox.hpp"
#include <cstdint>
#include <limits>
#include <type_traits>

const string CParaviewXMLFileWriter::FILE_EXT = ".vtu";

CParaviewXMLFileWriter::CParaviewXMLFileWriter(CParallelDataSorter *valDataSorter, bool valDoublePrecision) :
  CFileWriter(valDataSorter, FILE_EXT), doublePrecision(valDoublePrecision){

  /* Check for big endian. We have to swap bytes otherwise.
   * Since size of character is 1 byte when the character pointer
   *  is de-referenced it will contain only first byte of integer. ---*/

  bigEndian = false;
  unsigned int i = 1;
  char *c = (char*)&i;
  bigEndian = *c == 0;

}

CParaviewXMLFileWriter::~CParaviewXMLFileWriter()= default;

template <class T, class U>
void CParaviewXMLFileWriter::WriteDataArrayOfType(const vector<U>& buffer, VTKDatatype type, unsigned long size,
                                                  unsigned long globalSize, unsigned long offset) {
  if constexpr (std::is_same<T, U>::value) {
    WriteDataArray(buffer.data(), type, size, globalSize, offset);
  } else {
    const vector<T> converted(buffer.begin(), buffer.begin() + size);
    WriteDataArray(converted.data(), type, size, globalSize, offset);
  }
}

void CParaviewXMLFileWriter::WriteData(string filename){

  if (!dataSorter->GetConnectivitySorted()){
    SU2_MPI::Error("Connectivity must be sorted.", CURRENT_FUNCTION);
  }

  /*--- We always have 3 coords, independent of the actual value of nDim ---*/

  const int ncoords = 3;
  const unsigned short nDim = dataSorter->GetnDim();

  /*--- Array containing the field names we want to output ---*/

  const vector<string>& fieldNames = dataSorter->GetFieldNames();

  OpenMPIFile(filename);

  dataOffset = 0;

  /*--- Communicate the number of total points that will be
   written by each rank. After this communication, each proc knows how
   many poinnts will be written before its location in the file and the
   offsets can be correctly set. ---*/

  unsigned long myPoint, globalPoint;

  globalPoint = dataSorter->GetnPointsGlobal();
  myPoint     = dataSorter->GetnPoints();

  /*--- Compute our local number of elements, the required storage,
   and reduce the total number of elements and storage globally. ---*/

  unsigned long myElem, myElemStorage, globalElem, globalElemStorage;

  unsigned long nParallelLine = dataSorter->GetnElem(LINE),
                nParallelTria = dataSorter->GetnElem(TRIANGLE),
                nParallelQuad = dataSorter->GetnElem(QUADRILATERAL),
                nParallelTetr = dataSorter->GetnElem(TETRAHEDRON),
                nParallelHexa = dataSorter->GetnElem(HEXAHEDRON),
                nParallelPris = dataSorter->GetnElem(PRISM),
                nParallelPyra = dataSorter->GetnElem(PYRAMID);

  myElem            = dataSorter->GetnElem();
  myElemStorage     = dataSorter->GetnConn();
  globalElem        = dataSorter->GetnElemGlobal();
  globalElemStorage = dataSorter->GetnConnGlobal();

  /*--- The offsets into the connectivity array go up to globalElemStorage, use 64-bit
   integers for connectivity and offsets only when that does not fit in Int32. ---*/

  const bool connInt64 = globalElemStorage > static_cast<unsigned long>(std::numeric_limits<int32_t>::max());
  const auto connType = connInt64 ? VTKDatatype::INT64 : VTKDatatype::INT32;

  /*--- Precision of the coordinates and fields. ---*/

  const auto realType = doublePrecision ? VTKDatatype::FLOAT64 : VTKDatatype::FLOAT32;

  /* Write the ASCII XML header. Note that we use the appended format for the data,
  * which means that all data is appended at the end of the file in one binary blob.
  */

  if (!bigEndian){
    WriteMPIString("<VTKFile type=\"UnstructuredGrid\" version=\"1.0\" byte_order=\"LittleEndian\" header_type=\"UInt64\">\n", MASTER_NODE);
  } else {
    WriteMPIString("<VTKFile type=\"UnstructuredGrid\" version=\"1.0\" byte_order=\"BigEndian\" header_type=\"UInt64\">\n", MASTER_NODE);
  }

  WriteMPIString("<UnstructuredGrid>\n", MASTER_NODE);

  WriteMPIString("<Piece NumberOfPoints=\"" + std::to_string(globalPoint) + "\" NumberOfCells=\"" +
                 std::to_string(globalElem) + "\">\n", MASTER_NODE);
  WriteMPIString("<Points>\n", MASTER_NODE);
  AddDataArray(realType, "", ncoords, myPoint*ncoords, globalPoint*ncoords);
  WriteMPIString("</Points>\n", MASTER_NODE);
  WriteMPIString("<Cells>\n", MASTER_NODE);
  AddDataArray(connType, "connectivity", 1, myElemStorage, globalElemStorage);
  AddDataArray(connType, "offsets", 1, myElem, globalElem);
  AddDataArray(VTKDatatype::UINT8, "types", 1, myElem, globalElem);
  WriteMPIString("</Cells>\n", MASTER_NODE);

  WriteMPIString("<PointData>\n", MASTER_NODE);

  /*--- Adjust container start location to avoid point coords. ---*/

  unsigned short varStart = 2;
  if (nDim == 3) varStart++;

  /*--- Loop over all variables that have been registered in the output. ---*/

  unsigned short varCounter = varStart;
  for (unsigned long iField = varStart; iField < fieldNames.size(); iField++) {

    string fieldname = fieldNames[iField];
    fieldname.erase(remove(fieldname.begin(), fieldname.end(), '"'),
                    fieldname.end());

    /*--- Check whether this field is a vector or scalar. ---*/

    bool outputVariable = true, isVector = false;
    size_t found = fieldNames[iField].find("_x");
    if (found!=string::npos) {
      outputVariable = true;
      isVector        = true;
    }
    found = fieldNames[iField].find("_y");
    if (found!=string::npos) {
      /*--- We have found a vector, so skip the Y component. ---*/
      outputVariable = false;
      varCounter++;
    }
    found = fieldNames[iField].find("_z");
    if (found!=string::npos) {
      /*--- We have found a vector, so skip the Z component. ---*/
      outputVariable = false;
      varCounter++;
    }

    /*--- Write the point data as an <X,Y,Z> vector or a scalar. ---*/

    if (outputVariable && isVector) {

      /*--- Adjust the string name to remove the leading "X-" ---*/

      fieldname.erase(fieldname.end()-2,fieldname.end());

      AddDataArray(realType, fieldname, ncoords, myPoint*ncoords, globalPoint*ncoords);

    } else if (outputVariable) {

      AddDataArray(realType, fieldname, 1, myPoint, globalPoint);

    }

  }
  WriteMPIString("</PointData>\n", MASTER_NODE);
  WriteMPIString("</Piece>\n", MASTER_NODE);
  WriteMPIString("</UnstructuredGrid>\n", MASTER_NODE);

  /*--- Now write all the data we have previously defined into the binary section of the file ---*/

  WriteMPIString("<AppendedData encoding=\"raw\">\n_", MASTER_NODE);

  /*--- Load/write the 1D buffer of point coordinates. Note that we
   always have 3 coordinate dimensions, even for 2D problems. ---*/

  vector<double> dataBuffer(myPoint*ncoords);

  /*--- Write the staged point data with the precision requested by the user. ---*/

  auto writeRealArray = [&](unsigned long size, unsigned long globalSize, unsigned long offset) {
    if (realType == VTKDatatype::FLOAT64) {
      WriteDataArrayOfType<double>(dataBuffer, realType, size, globalSize, offset);
    } else {
      WriteDataArrayOfType<float>(dataBuffer, realType, size, globalSize, offset);
    }
  };

  for (auto iPoint = 0ul; iPoint < myPoint; iPoint++) {
    for (unsigned short iDim = 0; iDim < ncoords; iDim++) {
      if (nDim == 2 && iDim == 2) {
        dataBuffer[iPoint*ncoords + iDim] = 0.0;
      } else {
        dataBuffer[iPoint*ncoords + iDim] = SU2_TYPE::GetValue(dataSorter->GetData(iDim, iPoint));
      }
    }
  }

  writeRealArray(ncoords*myPoint, globalPoint*ncoords, dataSorter->GetnPointCumulative(rank)*ncoords);

  /*--- Load/write 1D buffers for the connectivity of each element type. ---*/

  vector<int64_t> connBuf(myElemStorage);
  vector<int64_t> offsetBuf(myElem);
  unsigned long iStorage = 0, iElemID = 0;

  auto copyToBuffer = [&](GeoType type, unsigned long nElem, unsigned short nPoints){
    for (auto iElem = 0ul; iElem < nElem; iElem++) {
      for (unsigned short iNode = 0; iNode < nPoints; iNode++){
        connBuf[iStorage+iNode] = static_cast<int64_t>(dataSorter->GetElemConnectivity(type, iElem, iNode)) - 1;
      }
      iStorage += nPoints;
      offsetBuf[iElemID++] = static_cast<int64_t>(iStorage + dataSorter->GetnElemConnCumulative(rank));
    }
  };

  copyToBuffer(LINE,          nParallelLine, N_POINTS_LINE);
  copyToBuffer(TRIANGLE,      nParallelTria, N_POINTS_TRIANGLE);
  copyToBuffer(QUADRILATERAL, nParallelQuad, N_POINTS_QUADRILATERAL);
  copyToBuffer(TETRAHEDRON,   nParallelTetr, N_POINTS_TETRAHEDRON);
  copyToBuffer(HEXAHEDRON,    nParallelHexa, N_POINTS_HEXAHEDRON);
  copyToBuffer(PRISM,         nParallelPris, N_POINTS_PRISM);
  copyToBuffer(PYRAMID,       nParallelPyra, N_POINTS_PYRAMID);

  if (connInt64) {
    WriteDataArrayOfType<int64_t>(connBuf, connType, myElemStorage, globalElemStorage,
                                  dataSorter->GetnElemConnCumulative(rank));
    WriteDataArrayOfType<int64_t>(offsetBuf, connType, myElem, globalElem, dataSorter->GetnElemCumulative(rank));
  } else {
    WriteDataArrayOfType<int32_t>(connBuf, connType, myElemStorage, globalElemStorage,
                                  dataSorter->GetnElemConnCumulative(rank));
    WriteDataArrayOfType<int32_t>(offsetBuf, connType, myElem, globalElem, dataSorter->GetnElemCumulative(rank));
  }

  /*--- Load/write the cell type for all elements in the file. ---*/

  vector<uint8_t> typeBuf(myElem);
  auto typeIter = typeBuf.begin();

  std::fill(typeIter, typeIter+nParallelLine, LINE);          typeIter += nParallelLine;
  std::fill(typeIter, typeIter+nParallelTria, TRIANGLE);      typeIter += nParallelTria;
  std::fill(typeIter, typeIter+nParallelQuad, QUADRILATERAL); typeIter += nParallelQuad;
  std::fill(typeIter, typeIter+nParallelTetr, TETRAHEDRON);   typeIter += nParallelTetr;
  std::fill(typeIter, typeIter+nParallelHexa, HEXAHEDRON);    typeIter += nParallelHexa;
  std::fill(typeIter, typeIter+nParallelPris, PRISM);         typeIter += nParallelPris;
  std::fill(typeIter, typeIter+nParallelPyra, PYRAMID);       typeIter += nParallelPyra;

  WriteDataArray(typeBuf.data(), VTKDatatype::UINT8, myElem, globalElem, dataSorter->GetnElemCumulative(rank));

  /*--- Loop over all variables that have been registered in the output. ---*/

  varCounter = varStart;
  for (unsigned long iField = varStart; iField < fieldNames.size(); iField++) {

    /*--- Check whether this field is a vector or scalar. ---*/

    bool outputVariable = true, isVector = false;
    size_t found = fieldNames[iField].find("_x");
    if (found!=string::npos) {
      outputVariable = true;
      isVector        = true;
    }
    found = fieldNames[iField].find("_y");
    if (found!=string::npos) {
      /*--- We have found a vector, so skip the Y component. ---*/
      outputVariable = false;
      varCounter++;
    }
    found = fieldNames[iField].find("_z");
    if (found!=string::npos) {
      /*--- We have found a vector, so skip the Z component. ---*/
      outputVariable = false;
      varCounter++;
    }

    /*--- Write the point data as an <X,Y,Z> vector or a scalar. ---*/

    if (outputVariable && isVector) {

      /*--- Load up the buffer for writing this rank's vector data. ---*/

      for (auto iPoint = 0ul; iPoint < myPoint; iPoint++) {
        for (unsigned short iDim = 0; iDim < ncoords; iDim++) {
          if (nDim == 2 && iDim == 2) {
            dataBuffer[iPoint*ncoords + iDim] = 0.0;
          } else {
            dataBuffer[iPoint*ncoords + iDim] = SU2_TYPE::GetValue(dataSorter->GetData(varCounter+iDim,iPoint));
          }
        }
      }

      writeRealArray(myPoint*ncoords, globalPoint*ncoords, dataSorter->GetnPointCumulative(rank)*ncoords);

      varCounter++;

    } else if (outputVariable) {


      /*--- For now, create a temp 1D buffer to load up the data for writing.
       This will be replaced with a derived data type most likely. ---*/

      for (auto iPoint = 0ul; iPoint < myPoint; iPoint++) {
        dataBuffer[iPoint] = SU2_TYPE::GetValue(dataSorter->GetData(varCounter,iPoint));
      }

      writeRealArray(myPoint, globalPoint, dataSorter->GetnPointCumulative(rank));

      varCounter++;
    }

  }

  WriteMPIString("</AppendedData>\n", MASTER_NODE);
  WriteMPIString("</VTKFile>\n", MASTER_NODE);

  CloseMPIFile();

}

void CParaviewXMLFileWriter::WriteDataArray(const void* data, VTKDatatype type, unsigned long arraySize,
                                            unsigned long globalSize, unsigned long offset){

  std::string typeStr;
  unsigned long typeSize = 0;

  GetTypeInfo(type, typeStr, typeSize);

  /*--- Compute the size of the data to write in bytes ---*/

  size_t byteSize = arraySize*typeSize;

  /*--- The total data size ---*/
  size_t totalByteSize = globalSize*typeSize;

  /*--- Only the master node writes the total size in bytes as unsigned long in front of the array data ---*/

  if (!WriteMPIBinaryData(&totalByteSize, sizeof(size_t), MASTER_NODE)){
    SU2_MPI::Error("Writing array size failed", CURRENT_FUNCTION);
  }

  /*--- Collectively write all the data ---*/

  if (!WriteMPIBinaryDataAll(data, byteSize, totalByteSize, offset*typeSize)){
    SU2_MPI::Error("Writing data array failed", CURRENT_FUNCTION);
  }
}

void CParaviewXMLFileWriter::AddDataArray(VTKDatatype type, string name,
                                          unsigned short nComponents, unsigned long arraySize, unsigned long globalSize){

  /*--- Add quotation marks around the arguments ---*/

  name = "\"" + name + "\"";

  string nComp ="\"" + PrintingToolbox::to_string(nComponents) + "\"";

  /*--- Full precision ASCII output of offset for 32 bit integer ---*/

  stringstream ss;
  ss.precision(10); ss.setf(std::ios::fixed, std::ios::floatfield);
  ss <<  "\"" << dataOffset <<  "\"";
  string offsetStr = ss.str();

  std::string typeStr;
  unsigned long typeSize = 0;

  GetTypeInfo(type, typeStr, typeSize);

  /*--- Total data size ---*/

  size_t totalByteSize = globalSize*typeSize;

  /*--- Write the ASCII XML header information for this array ---*/

  WriteMPIString(string("<DataArray type=") + typeStr +
                 string(" Name=") + name +
                 string(" NumberOfComponents= ") + nComp +
                 string(" offset=") + offsetStr +
                 string(" format=\"appended\"/>\n"), MASTER_NODE);

  dataOffset += totalByteSize + sizeof(size_t);

}
