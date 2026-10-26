/*!
 * \file CSU2BinaryMeshReaderFVM.cpp
 * \brief Reads a native SU2 binary grid into linear partitions for the
 *        finite volume solver (FVM).
 * \author T. Economon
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

#include "../../../include/geometry/meshreader/CSU2BinaryMeshReaderFVM.hpp"

CSU2BinaryMeshReaderFVM::CSU2BinaryMeshReaderFVM(CConfig* valConfig, unsigned short iZone, unsigned short nZone)
    : CSU2BinaryMeshReaderBase(valConfig, iZone, nZone) {
  actuatorDisk = (((config->GetnMarkerActDiskInlet() != 0) || (config->GetnMarkerActDiskOutlet() != 0)) &&
                  ((config->GetKindSU2() == Su2Component::SU2_CFD) ||
                   ((config->GetKindSU2() == Su2Component::SU2_DEF) && (config->GetActDiskSU2DEF()))));
  if (config->GetActDiskDoubleSurface()) actuatorDisk = false;

  /* Read the basic metadata and perform some basic error checks. */
  ReadMetadata(valConfig);

  /* If the mesh contains an actuator disk as a single surface,
   we need to first split the surface into repeated points and update
   the connectivity for each element touching the surface. */
  if (actuatorDisk) SplitActuatorDiskSurface();

  /* Read and store the points, interior elements, and surface elements.
   We store only the points and interior elements on our rank's linear
   partition, but the master stores the entire set of surface connectivity. */
  meshFile = fopen(meshFilename.c_str(), "rb");
  if (!meshFile)
    SU2_MPI::Error(
        string("Error opening SU2 binary grid file ") + meshFilename + string(". Check that the file exists"),
        CURRENT_FUNCTION);

  FastForwardToMyZone();
  ReadVolumeElementConnectivity();
  ReadPointCoordinates();
  ReadSurfaceElementConnectivity();

  fclose(meshFile);
}

CSU2BinaryMeshReaderFVM::~CSU2BinaryMeshReaderFVM() = default;

void CSU2BinaryMeshReaderFVM::SplitActuatorDiskSurface() { SU2_MPI::Error("Not implemented yet", CURRENT_FUNCTION); }
