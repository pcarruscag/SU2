/*!
 * \file CSU2BinaryMeshReaderBase.cpp
 * \brief Helper class for the reading of a native SU2 binary grid file.
 * \author T. Economon, E. van der Weide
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

#include "../../../include/toolboxes/CLinearPartitioner.hpp"
#include "../../../include/geometry/meshreader/CSU2BinaryMeshReaderBase.hpp"

#include <cstdio>
#include <set>

CSU2BinaryMeshReaderBase::CSU2BinaryMeshReaderBase(CConfig* valConfig, unsigned short iZone, unsigned short nZone)
    : CSU2MeshReaderBase(valConfig, iZone, nZone) {}

CSU2BinaryMeshReaderBase::~CSU2BinaryMeshReaderBase(void) = default;

int CSU2BinaryMeshReaderBase::FileSeek64(FILE* file, int64_t offset, int whence) {
#if defined(_WIN32)
  return _fseeki64(file, offset, whence);
#else
  return fseeko(file, static_cast<off_t>(offset), whence);
#endif
}

int64_t CSU2BinaryMeshReaderBase::FileTell64(FILE* file) {
#if defined(_WIN32)
  return _ftelli64(file);
#else
  return static_cast<int64_t>(ftello(file));
#endif
}

void CSU2BinaryMeshReaderBase::ReadConnectivityType() {
  /*--- Initialize the byte swapping to false and
        read the size of the connectivity type. ---*/
  swapBytes = false;
  ReadBinaryData<int>(&sizeConnType, 1);

  /*--- Check if byte swapping must be applied. ---*/
  if ((sizeConnType != 4) && (sizeConnType != 8)) {
    SwapBytes((char*)&sizeConnType, sizeof(int), 1);
    swapBytes = true;
  }

  /*--- The size of the connectivity type must be either 4 or 8. ---*/
  if ((sizeConnType != 4) && (sizeConnType != 8))
    SU2_MPI::Error(string("The file ") + meshFilename + string(" is not a valid SU2 binary file"), CURRENT_FUNCTION);
}

void CSU2BinaryMeshReaderBase::ReadMetadata(CConfig* config) {
  const bool harmonicBalance = config->GetTimeMarching() == TimeMarching::HARMONIC_BALANCE;
  const bool multizoneFile = config->GetMultizoneMesh();

  /*--- Open the grid file and check if it went OK. ---*/
  meshFile = fopen(meshFilename.c_str(), "rb");
  if (!meshFile)
    SU2_MPI::Error(
        string("Error opening SU2 binary grid file ") + meshFilename + string(". Check that the file exists"),
        CURRENT_FUNCTION);

  /*--- Read the size of the connectivity type and check if byte swapping
        must be applied. ---*/
  ReadConnectivityType();

  /*--- Check for a harmonic balance simulation. If So, the data of the
        first zone can be read. Otherwise jump to the location of the
        current zone. ---*/
  if (harmonicBalance) {
    if (rank == MASTER_NODE) cout << "Reading time instance " << config->GetiInst() + 1 << "." << endl;
    FileSeek64(meshFile, 2 * sizeof(int), SEEK_SET);
  } else {
    FastForwardToMyZone();
    if (nZones > 1 && multizoneFile) {
      if (rank == MASTER_NODE) cout << "Reading zone " << myZone << " from native SU2 binary mesh." << endl;
    }
  }

  /*--- Read the meta data from the current position. ---*/
  ReadMetadataZone(true);

  /*--- Close the grid file again. ---*/
  fclose(meshFile);
}

void CSU2BinaryMeshReaderBase::ReadPointCoordinates() {
  /* No support yet for actuator disks */
  if (actuatorDisk) SU2_MPI::Error("No support for actuator disks yet", CURRENT_FUNCTION);

  /* Jump over the number of points, because it is already known, and
     determine the position in the file where the point section ends. */
  FileSeek64(meshFile, sizeConnType, SEEK_CUR);
  auto posEndPoint = FileTell64(meshFile) + numberOfGlobalPoints * (dimension * sizeof(double) + sizeConnType);

  /* Define a linear partitioner for the points. */
  CLinearPartitioner pointPartitioner(numberOfGlobalPoints, 0);

  /* Jump to the position in the file where the points are stored
     that this rank must read. */
  const auto firstIndex = pointPartitioner.GetFirstIndexOnRank(rank);
  FileSeek64(meshFile, firstIndex * (dimension * sizeof(double) + sizeConnType), SEEK_CUR);

  /* Determine the number of local points and prepare the local
     data structure to store the point coordinates. */
  numberOfLocalPoints = pointPartitioner.GetSizeOnRank(rank);
  localPointCoordinates.resize(dimension);
  for (int k = 0; k < dimension; k++) localPointCoordinates[k].resize(numberOfLocalPoints);

  /*--- Read the point coordinates into our data structure. ---*/
  for (unsigned long i = 0; i < numberOfLocalPoints; ++i) {
    double coords[3];
    ReadBinaryData<double>(coords, dimension);
    FileSeek64(meshFile, sizeConnType, SEEK_CUR);

    for (unsigned short iDim = 0; iDim < dimension; iDim++) {
      localPointCoordinates[iDim][i] = coords[iDim];
    }
  }

  /* Jump to the end of the coordinate section. */
  FileSeek64(meshFile, posEndPoint, SEEK_SET);
}

void CSU2BinaryMeshReaderBase::ReadVolumeElementConnectivity() {
  /* Jump over the zone ID, number of dimensions and number of elements,
     because this information is already known. */
  FileSeek64(meshFile, sizeConnType + 2 * sizeof(int), SEEK_CUR);

  /* Get a linear partitioner of the elements. */
  CLinearPartitioner elemPartitioner(numberOfGlobalElements, 0);

  /* Determine the position at the end of the offset array, where
     the total size of the connectivity is stored. */
  const auto firstIndex = elemPartitioner.GetFirstIndexOnRank(rank);
  const auto posSizeGlobalConn = FileTell64(meshFile) + numberOfGlobalElements * sizeConnType;

  /* Jump to position in the file where the offset data is stored for
     the element range this rank will read. Allocate the memory for
     this offset array. */
  FileSeek64(meshFile, firstIndex * sizeConnType, SEEK_CUR);
  numberOfLocalElements = elemPartitioner.GetSizeOnRank(rank);
  vector<uint64_t> offset(numberOfLocalElements + 1);

  /* Read the offset array from the file. It will be stored as uint64_t,
     but it may be stored differently in the file. */
  if (sizeConnType == 4) {
    vector<uint32_t> tmp(offset.size());
    ReadBinaryData<uint32_t>(tmp.data(), tmp.size());
    for (size_t i = 0; i < tmp.size(); ++i) offset[i] = static_cast<uint64_t>(tmp[i]);
  } else {
    ReadBinaryData<uint64_t>(offset.data(), offset.size());
  }

  /* Jump to the location where the total size of the connectivity array
     is stored and read the size. Determine the location of the end of
     the connectivity array. */
  FileSeek64(meshFile, posSizeGlobalConn, SEEK_SET);
  const auto sizeGlobalConn = ReadBinaryNEntities();
  const auto posEndConn = FileTell64(meshFile) + sizeGlobalConn * sizeConnType;

  /* Read the connectivity data of the elements this rank should read.
     Store the data in uint64_t. */
  const auto sizeConn = offset.back() - offset[0];
  vector<uint64_t> connBuff(sizeConn);
  FileSeek64(meshFile, offset[0] * sizeConnType, SEEK_CUR);

  if (sizeConnType == 4) {
    vector<uint32_t> tmp(connBuff.size());
    ReadBinaryData<uint32_t>(tmp.data(), tmp.size());
    for (size_t i = 0; i < tmp.size(); ++i) connBuff[i] = static_cast<uint64_t>(tmp[i]);
  } else {
    ReadBinaryData<uint64_t>(connBuff.data(), connBuff.size());
  }

  /* Jump to the end of the connectivity data. */
  FileSeek64(meshFile, posEndConn, SEEK_SET);

#ifdef HAVE_MPI

  /* Update the offset, such that it corresponds to the data in the
     local connectivity buffer. */
  for (size_t i = 1; i < offset.size(); ++i) offset[i] -= offset[0];
  offset[0] = 0;

  /* Get a linear partitioner of the points. */
  CLinearPartitioner pointPartitioner(numberOfGlobalPoints, 0);

  /*--- Determine the ranks on which the elements must actually be stored.
        Note that an element can be stored on multiple ranks, as the points
        must be surrounded by all its elements. ---*/
  std::vector<int> ranksElements;
  ranksElements.reserve(numberOfLocalElements);
  std::vector<uint64_t> numberOfRanksElements(numberOfLocalElements + 1);
  numberOfRanksElements[0] = 0;

  for (unsigned long i = 0; i < numberOfLocalElements; ++i) {
    /* Determine the ranks where this element must be stored by looping
       over its nodes. */
    set<int> ranksThisElem;
    for (uint64_t j = offset[i] + 1; j < (offset[i + 1] - 1); ++j) {
      auto rankNode = pointPartitioner.GetRankContainingIndex(connBuff[j]);
      ranksThisElem.insert(static_cast<int>(rankNode));
    }

    /* Store the data. */
    numberOfRanksElements[i + 1] = numberOfRanksElements[i] + ranksThisElem.size();
    for (auto rankElem : ranksThisElem) ranksElements.push_back(rankElem);
  }

  /* Create the send buffers. Both the size of each connectivity
     information and the connectivity information itself is stored.*/
  std::vector<std::vector<unsigned long>> sendBuf;
  sendBuf.resize(size);

  for (unsigned long i = 0; i < numberOfLocalElements; ++i) {
    for (uint64_t j = numberOfRanksElements[i]; j < numberOfRanksElements[i + 1]; ++j) {
      const int ii = ranksElements[j];

      auto sizeThisConn = offset[i + 1] - offset[i];
      sendBuf[ii].push_back(sizeThisConn);
      for (uint64_t k = offset[i]; k < offset[i + 1]; ++k) sendBuf[ii].push_back(connBuff[k]);
    }
  }

  /* Determine the number of ranks from which this rank will receive data.
     Allow for self communication. */
  int nRankRecv;
  vector<int> sendToRank(size, 0), sizeSend(size, 1);
  for (auto rankElem : ranksElements) sendToRank[rankElem] = 1;
  SU2_MPI::ReduceScatter(sendToRank.data(), &nRankRecv, sizeSend.data(), MPI_INT, MPI_SUM, SU2_MPI::GetComm());

  /* Explicitly delete the memory that is not needed anymore. */
  vector<uint64_t>().swap(offset);
  vector<uint64_t>().swap(connBuff);
  vector<int>().swap(sizeSend);

  /* Determine the number of ranks to which this rank will send data
     and allocate the memory for the send requests. */
  int nRankSend = 0;
  for (int i = 0; i < size; ++i) {
    if (sendToRank[i]) ++nRankSend;
  }

  vector<SU2_MPI::Request> sendReqs(nRankSend);

  /* Send the data using non-blocking sends. */
  nRankSend = 0;
  for (int i = 0; i < size; ++i) {
    if (sendToRank[i]) {
      SU2_MPI::Isend(sendBuf[i].data(), sendBuf[i].size(), MPI_UNSIGNED_LONG, i, i, SU2_MPI::GetComm(),
                     &sendReqs[nRankSend]);
      ++nRankSend;
    }
  }

  /* Define the receive buffers and receive the messages. */
  std::vector<std::vector<unsigned long>> recvBuf;
  recvBuf.resize(size);

  for (int i = 0; i < nRankRecv; ++i) {
    SU2_MPI::Status status;
    SU2_MPI::Probe(MPI_ANY_SOURCE, rank, SU2_MPI::GetComm(), &status);
    int rankRecv = status.MPI_SOURCE;

    int sizeMess;
    SU2_MPI::GetCount(&status, MPI_UNSIGNED_LONG, &sizeMess);
    recvBuf[rankRecv].resize(sizeMess);
    SU2_MPI::Recv(recvBuf[rankRecv].data(), sizeMess, MPI_UNSIGNED_LONG, rankRecv, rank, SU2_MPI::GetComm(), &status);
  }

  /* Complete the non-blocking sends and release the memory of the send buffers. */
  SU2_MPI::Waitall(nRankSend, sendReqs.data(), MPI_STATUSES_IGNORE);
  for (int i = 0; i < size; ++i) {
    if (sendToRank[i]) vector<unsigned long>().swap(sendBuf[i]);
  }

  /* Synchronize the MPI ranks, because wild cards have been used. */
  SU2_MPI::Barrier(SU2_MPI::GetComm());

  /*--- Store the information in the receive buffers in the offset and connBuff
        vectors, such that it is consistent with the information without MPI.
        Release the memory of the receive buffers afterwards. ---*/
  offset.push_back(0);
  for (int i = 0; i < size; ++i) {
    if (recvBuf[i].size() > 0) {
      size_t ind = 0;
      while (ind < recvBuf[i].size()) {
        auto nItems = recvBuf[i][ind++];
        offset.push_back(offset.back() + nItems);
        for (unsigned long j = 0; j < nItems; ++j, ++ind) connBuff.push_back(recvBuf[i][ind]);
      }
      vector<unsigned long>().swap(recvBuf[i]);
    }
  }

#endif

  /*--- Extract the connectivity data from conn_buf and store the data
        in the appropriate member variables. ---*/
  numberOfLocalElements = offset.size() - 1;
  array<unsigned long, N_POINTS_HEXAHEDRON> connectivity{};

  for (unsigned long i = 0; i < numberOfLocalElements; ++i) {
    auto ind = offset[i];
    auto sizeThisElem = static_cast<unsigned short>(offset[i + 1] - offset[i]);
    auto vtkType = connBuff[ind++];
    const auto nPointsElem = NPointsOfElementType(static_cast<unsigned short>(vtkType));
    if (sizeThisElem != (nPointsElem + 2))
      SU2_MPI::Error("Wrong number of items in volume connectivity", CURRENT_FUNCTION);

    for (unsigned short j = 0; j < nPointsElem; ++j, ++ind) connectivity[j] = connBuff[ind];
    auto globalIndex = connBuff[ind];

    localVolumeElementConnectivity.push_back(globalIndex);
    localVolumeElementConnectivity.push_back(vtkType);
    /// TODO: Use a compressed format.
    for (unsigned short j = 0; j < N_POINTS_HEXAHEDRON; ++j) {
      localVolumeElementConnectivity.push_back(connectivity[j]);
    }
  }
}

void CSU2BinaryMeshReaderBase::ReadSurfaceElementConnectivity() {
  /* The number of surface markers is already known, so jump over it. */
  FileSeek64(meshFile, sizeof(int), SEEK_CUR);

  /* Allocate the memory for the first index of the connectivity of the
     surface elements and the marker names. Note that all ranks store
     the entire surface connectivity. */
  surfaceElementConnectivity.resize(numberOfMarkers);
  markerNames.resize(numberOfMarkers);

  array<unsigned long, N_POINTS_HEXAHEDRON> connectivity{};

  /* Loop over the number of markers. */
  for (unsigned long iMarker = 0; iMarker < numberOfMarkers; ++iMarker) {
    /* Read the name of the surface marker. */
    char charStr[SU2_STRING_SIZE];
    ReadBinaryData<char>(charStr, SU2_STRING_SIZE);
    charStr[SU2_STRING_SIZE - 1] = '\0';
    markerNames[iMarker] = string(charStr);

    /*--- Throw an error if we find deprecated references to SEND_RECEIVE
           boundaries in the mesh. ---*/
    if (markerNames[iMarker] == "SEND_RECEIVE")
      SU2_MPI::Error(
          "Mesh file contains deprecated SEND_RECEIVE marker!\n"
          "Please remove any SEND_RECEIVE markers from the SU2 binary mesh.",
          CURRENT_FUNCTION);

    /* Read the number of elements for this boundary marker. */
    const auto nElemBound = ReadBinaryNEntities();

    /*--- Read the offset array from the file. It will be stored as
          uint64_t, but it may be stored differently in the file. ---*/
    vector<uint64_t> offset(nElemBound + 1);
    if (sizeConnType == 4) {
      vector<uint32_t> tmp(offset.size());
      ReadBinaryData<uint32_t>(tmp.data(), tmp.size());
      for (size_t i = 0; i < tmp.size(); ++i) offset[i] = static_cast<uint64_t>(tmp[i]);
    } else {
      ReadBinaryData<uint64_t>(offset.data(), offset.size());
    }

    /*--- Read the connectivity and store it in a buffer.
          Always use uint64_t for this internally. ---*/
    vector<uint64_t> connBuff(offset.back());
    if (sizeConnType == 4) {
      vector<uint32_t> tmp(connBuff.size());
      ReadBinaryData<uint32_t>(tmp.data(), tmp.size());
      for (size_t i = 0; i < tmp.size(); ++i) connBuff[i] = static_cast<uint64_t>(tmp[i]);
    } else {
      ReadBinaryData<uint64_t>(connBuff.data(), connBuff.size());
    }

    /*--- Loop over the surface elements to store the connectivity
          in the required data structures. ---*/
    for (unsigned long i = 0; i < nElemBound; ++i) {
      auto ind = offset[i];
      auto sizeThisElem = static_cast<unsigned short>(offset[i + 1] - offset[i]);
      auto vtkType = connBuff[ind++];
      const auto nPointsElem = NPointsOfElementType(static_cast<unsigned short>(vtkType));
      if (sizeThisElem != (nPointsElem + 1))
        SU2_MPI::Error("Wrong number of items in surface connectivity", CURRENT_FUNCTION);

      if (dimension == 3 && vtkType == LINE) {
        SU2_MPI::Error(
            "Line boundary conditions are not possible for 3D calculations.\n"
            "Please check the SU2 binary file.",
            CURRENT_FUNCTION);
      }

      for (unsigned short j = 0; j < nPointsElem; ++j, ++ind) connectivity[j] = connBuff[ind];

      surfaceElementConnectivity[iMarker].push_back(0);
      surfaceElementConnectivity[iMarker].push_back(vtkType);
      for (unsigned short j = 0; j < N_POINTS_HEXAHEDRON; ++j) {
        surfaceElementConnectivity[iMarker].push_back(connectivity[j]);
      }
    }
  }
}

void CSU2BinaryMeshReaderBase::FastForwardToMyZone() {
  /*--- Jump to the position where the data starts for the first zone. ---*/
  FileSeek64(meshFile, 2 * sizeof(int), SEEK_SET);

  /*--- If there is only a single zone, or if this file holds a mesh that is
        shared by all problem zones (MULTIZONE_MESH= NO), there is nothing to
        skip: every zone reads the same (first) block of data, exactly as the
        ASCII reader does. ---*/
  if (nZones == 1 || !config->GetMultizoneMesh()) return;

  /*--- Loop over the lower numbered zones, skipping their metadata (without
        overwriting the current zone's, which is read separately afterwards
        by ReadMetadata()). ---*/
  for (int zone = 0; zone < myZone; ++zone) ReadMetadataZone(false);
}

uint64_t CSU2BinaryMeshReaderBase::ReadBinaryNEntities() {
  /*--- Define the return value as an uint64_t. ---*/
  uint64_t nEntities;

  /*--- Read the actual data, depending on the connectivity type. ---*/
  if (sizeConnType == 4) {
    uint32_t dummy;
    ReadBinaryData<uint32_t>(&dummy, 1);
    nEntities = static_cast<uint64_t>(dummy);
  } else {
    ReadBinaryData<uint64_t>(&nEntities, 1);
  }

  return nEntities;
}

void CSU2BinaryMeshReaderBase::ReadMetadataZone(bool storeMetadata) {
  /*--- Skip the zone ID and read the number of dimensions. storeMetadata is
        false when this call is only being used to skip over a lower-numbered
        zone's data (from FastForwardToMyZone): the file-position arithmetic
        below still has to run, but its results must not overwrite the
        members already holding the current (target) zone's metadata. ---*/
  int nDim;
  FileSeek64(meshFile, sizeof(int), SEEK_CUR);
  ReadBinaryData<int>(&nDim, 1);
  if (storeMetadata) dimension = static_cast<unsigned short>(nDim);

  /*--- Read the number of elements. ---*/
  const auto nElem = ReadBinaryNEntities();
  if (storeMetadata) numberOfGlobalElements = static_cast<unsigned long>(nElem);

  /*--- Jump to the end of the offset section, read the size of
        the connectivity and jump over it. ---*/
  FileSeek64(meshFile, nElem * sizeConnType, SEEK_CUR);
  const auto sizeConn = ReadBinaryNEntities();
  FileSeek64(meshFile, sizeConn * sizeConnType, SEEK_CUR);

  /*--- Read the number of points and jump over the coordinate section. ---*/
  const auto nPoints = ReadBinaryNEntities();
  if (storeMetadata) numberOfGlobalPoints = static_cast<unsigned long>(nPoints);
  FileSeek64(meshFile, nPoints * (nDim * sizeof(double) + sizeConnType), SEEK_CUR);

  /*--- Read the number of markers and loop over them. ---*/
  int nMark;
  ReadBinaryData<int>(&nMark, 1);
  if (storeMetadata) numberOfMarkers = static_cast<unsigned long>(nMark);

  for (int mark = 0; mark < nMark; ++mark) {
    /*--- Jump over the name of the marker and read
          the number of surface elements. ---*/
    FileSeek64(meshFile, SU2_STRING_SIZE * sizeof(char), SEEK_CUR);
    const auto nElemMark = ReadBinaryNEntities();

    /*--- Jump to the end of the offset section of this marker, read
          the size of the connectivity and jump over it. ---*/
    FileSeek64(meshFile, nElemMark * sizeConnType, SEEK_CUR);
    const auto sizeConnMark = ReadBinaryNEntities();
    FileSeek64(meshFile, sizeConnMark * sizeConnType, SEEK_CUR);
  }
}
