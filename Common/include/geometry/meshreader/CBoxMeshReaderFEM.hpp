/*!
 * \file CBoxMeshReaderFEM.hpp
 * \brief Header file for the class CBoxMeshReaderFEM.
 *        The implementations are in the <i>CBoxMeshReaderFEM.cpp</i> file.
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

#pragma once

#include "CMeshReaderBase.hpp"

/*!
 * \class CBoxMeshReaderFEM
 * \brief Reads a 3D box grid into linear partitions for the finite element solver (FEM).
 * \author: T. Economon, E. van der Weide
 */
class CBoxMeshReaderFEM final : public CMeshReaderBase {
 private:
  unsigned long nNode; /*!< \brief Number of grid nodes in the x-direction. */
  unsigned long mNode; /*!< \brief Number of grid nodes in the y-direction. */
  unsigned long pNode; /*!< \brief Number of grid nodes in the z-direction. */

  su2double lx; /*!< \brief Length of the domain in the x-direction. */
  su2double ly; /*!< \brief Length of the domain in the y-direction. */
  su2double lz; /*!< \brief Length of the domain in the z-direction. */

  su2double ox; /*!< \brief Offset of the domain from 0.0 in the x-direction. */
  su2double oy; /*!< \brief Offset of the domain from 0.0 in the y-direction. */
  su2double oz; /*!< \brief Offset of the domain from 0.0 in the z-direction. */

  unsigned short kindElem;  /*!< \brief VTK identifier of the interior elements. */
  unsigned short kindBound; /*!< \brief VTK identifier of the surface elements. */

  unsigned short nPolySol; /*!< \brief Polynomial degree of the solution. */

  /*!
   * \brief Computes and stores the grid points based on an analytic definition of a box grid.
   */
  void ComputeBoxPointCoordinates();

  /*!
   * \brief Computes and stores the volume element connectivity based on an analytic definition of a box grid.
   */
  void ComputeBoxVolumeConnectivity();

  /*!
   * \brief Computes and stores the surface element connectivity based on an analytic definition of a box grid.
   */
  void ComputeBoxSurfaceConnectivity();

 public:
  /*!
   * \brief Constructor of the CBoxMeshReaderFEM class.
   */
  CBoxMeshReaderFEM(const CConfig* valConfig, unsigned short iZone, unsigned short nZone);

  /*!
   * \brief Destructor of the CBoxMeshReaderFEM class.
   */
  ~CBoxMeshReaderFEM(void) override;
};
