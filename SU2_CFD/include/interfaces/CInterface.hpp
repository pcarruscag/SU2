/*!
 * \file CInterface.hpp
 * \brief Declarations and inlines of the transfer structure.
 *        The subroutines and functions are in the physics folders.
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

#pragma once

#include "../../../Common/include/parallelization/mpi_structure.hpp"
#include "../../../Common/include/containers/C2DContainer.hpp"
#include "../../../Common/include/option_structure.hpp"

#include <cmath>
#include <string>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <iostream>
#include <vector>
#include <stdlib.h>
#include <stdio.h>

class CConfig;
class CGeometry;
class CSolver;
class CInterpolator;

using namespace std;

/*!
 * \class CInterface
 * \ingroup Interfaces
 * \brief Main class for defining the physical transfer of information.
 * \author R. Sanchez
 * \version 8.5.0 "Harrier"
 */

class CInterface {
protected:

  const int rank;   /*!< \brief MPI Rank. */
  const int size;   /*!< \brief MPI Size. */

  su2double *physicalConstants = nullptr;
  su2double *donorVariable = nullptr;
  su2double *targetVariable = nullptr;
  bool valAggregated = false;

  unsigned short interfaceType; /*!< \brief The type of interface. */

  /*--- Mixing Plane interface variable ---*/
  su2double *spanValueCoeffTarget = nullptr;
  unsigned short *spanLevelDonor = nullptr;
  unsigned short nSpanMaxAllZones = 0;

  unsigned short nVar = 0;
  static constexpr size_t MAXNDIM = 3;  /*!< \brief Max number of space dimensions, used in some static arrays. */

public:
  /*!
   * \brief Constructor of the class.
   */
  CInterface();

  /*!
   * \overload
   * \param[in] valNVar - Number of variables that need to be transferred.
   * \param[in] nConst - Number of physical constants that need to be taken into account.
   */
  CInterface(unsigned short valNVar, unsigned short nConst);

  /*!
   * \brief Destructor of the class.
   */
  virtual ~CInterface();

  /*!
   * \brief Interpolate data and broadcast it into all processors, for nonmatching meshes.
   * \param[in] interpolator - Object defining the interpolation.
   * \param[in] donorSolution - Solution from the donor mesh.
   * \param[in] targetSolution - Solution from the target mesh.
   * \param[in] donorGeometry - Geometry of the donor mesh.
   * \param[in] targetGeometry - Geometry of the target mesh.
   * \param[in] donorConfig - Definition of the problem at the donor mesh.
   * \param[in] targetConfig - Definition of the problem at the target mesh.
   */
  void BroadcastData(const CInterpolator& interpolator,
                     CSolver *donorSolution, CSolver *targetSolution,
                     CGeometry *donorGeometry, CGeometry *targetGeometry,
                     const CConfig *donorConfig, const CConfig *targetConfig);

protected:
  /*!
   * \brief A virtual member.
   */
  inline virtual void GetPhysicalConstants(CSolver *donorSolution, CSolver *targetSolution,
                                            CGeometry *donorGeometry, CGeometry *targetGeometry,
                                            const CConfig *donorConfig, const CConfig *targetConfig) { }
  /*!
   * \brief A virtual member.
   * \param[in] donorSolution - Solution from the donor mesh.
   * \param[in] donorGeometry - Geometry of the donor mesh.
   * \param[in] donorConfig - Definition of the problem at the donor mesh.
   * \param[in] markerDonor - Index of the donor marker.
   * \param[in] vertexDonor - Index of the donor vertex.
   */
  virtual void GetDonorVariable(CSolver *donorSolution, CGeometry *donorGeometry,
                                 const CConfig *donorConfig, unsigned long markerDonor,
                                 unsigned long vertexDonor, unsigned long pointDonor) = 0;

  /*!
   * \brief A virtual member.
   * \param[in] donorConfig - Definition of the problem at the donor mesh.
   * \param[in] donorGeometry - Geometry of the donor mesh.
   * \param[in] targetConfig - Definition of the problem at the target mesh.
   * \param[in] targetGeometry - Geometry of the target mesh.
   */
  inline virtual void GetDonorVelocityRotatingFrame(const CConfig *donorConfig, CGeometry *donorGeometry,
                                 const CConfig *targetConfig, CGeometry *targetGeometry) {}

  /*!
   * \brief Initializes the target variable.
   * \param[in] targetSolution - Solution from the target mesh.
   * \param[in] markerTarget - Index of the target marker.
   * \param[in] vertexTarget - Index of the target vertex.
   * \param[in] nDonorPoints - Number of donor points.
   */
  inline virtual void InitializeTargetVariable(CSolver *targetSolution, unsigned long markerTarget,
                                                unsigned long vertexTarget, unsigned short nDonorPoints){
    for (unsigned short iVar = 0; iVar < nVar; iVar++) targetVariable[iVar] = 0.0;
  }

  /*!
   * \brief Recovers the target variable from the buffer of su2doubles that was broadcast.
   * \param[in] bcastVariable - Broadcast variable.
   * \param[in] donorCoeff - value of the donor coefficient.
   */
  inline virtual void RecoverTargetVariable(const su2double *bcastVariable, su2double donorCoeff) {
    for (auto iVar = 0u; iVar < nVar; iVar++) targetVariable[iVar] += donorCoeff * bcastVariable[iVar];
  }

  /*!
   * \brief Recovers the target variable at the endwall from the buffer of su2doubles that was broadcast for mixing plane interfaces.
   * \param[in] bcastVariable - Broadcast variable.
   * \param[in] idx - Index of the target point.
   */
  inline virtual void RecoverTargetSpanEndwall(const su2activevector &bcastVariable, unsigned long idx) { }

  /*!
   * \brief Recovers the target variable at the span from the buffer of su2doubles that was broadcast for mixing plane interfaces.
   * \param[in] bcastVariable - Broadcast variable.
   * \param[in] idx - Index of the target point.
   * \param[in] donorCoeff - value of the donor coefficient.
   */
  inline virtual void RecoverTargetSpan(const su2activevector &bcastVariable, unsigned long idx, su2double donorCoeff) { }

  /*!
   * \brief A virtual member.
   * \param[in] targetSolution - Solution from the target mesh.
   * \param[in] targetGeometry - Geometry of the target mesh.
   * \param[in] targetConfig - Definition of the problem at the target mesh.
   * \param[in] markerTarget - Index of the target marker.
   * \param[in] vertexTarget - Index of the target vertex.
   * \param[in] pointTarget - Index of the target point.
   */
  virtual void SetTargetVariable(CSolver *targetSolution, CGeometry *targetGeometry,
                                  const CConfig *targetConfig, unsigned long markerTarget,
                                  unsigned long vertexTarget, unsigned long pointTarget) = 0;

  /*!
   * \brief A virtual member.
   * \param[in] donorGeometry - Geometry of the target mesh.
   * \param[in] targetGeometry - Geometry of the target mesh.
   * \param[in] donorZone - Index of the donorZone.
   */
  inline virtual void SetAverageTurboGeoValues(CGeometry *donorGeometry, CGeometry *targetGeometry,
                                               unsigned short donorZone) { }

public:
  /*!
   * \brief A virtual member.
   * \param[in] donorConfig - Definition of the problem at the donor mesh.
   * \param[in] targetConfig - Definition of the problem at the target mesh.
   */
  inline virtual void SetSpanWiseLevels(const CConfig *donorConfig, const CConfig *targetConfig) { }

  /*!
   * \brief Interpolate data and broadcast it into all processors, for nonmatching meshes.
   * \param[in] interpolator - Object defining the interpolation.
   * \param[in] donorSolution - Solution from the donor mesh.
   * \param[in] targetSolution - Solution from the target mesh.
   * \param[in] donorGeometry - Geometry of the donor mesh.
   * \param[in] targetGeometry - Geometry of the target mesh.
   * \param[in] donorConfig - Definition of the problem at the donor mesh.
   * \param[in] targetConfig - Definition of the problem at the target mesh.
   */
  inline virtual void BroadcastDataMixingPlane(const CInterpolator& interpolator,
                     CSolver *donorSolution, CSolver *targetSolution,
                     CGeometry *donorGeometry, CGeometry *targetGeometry,
                     const CConfig *donorConfig, const CConfig *targetConfig) { };


  /*!
   * \brief Set the contact resistance value for the solid-to-solid heat transfer interface.
   * \param[in] contactResistance - Contact resistance value in m^2/W
   */
  inline virtual void SetContactResistance(su2double contactResistance) {};

  /*!
   * \brief Set the type of an interface
   * \param[in] valInterfaceType - The type of interface
   */
  void SetInterfaceType(unsigned short valInterfaceType) { interfaceType = valInterfaceType; }

  /*!
   * \brief Get the type of an interface
   */
  unsigned short GetInterfaceType(void) const { return interfaceType; }

  /*!
   * \brief These can be used to chain interfaces between the same zones but for other variables,
   * without having to mix physics in the interface classes. Currently this is used for FSI+CHT.
   */
  EnumTransfer nextInterfaceType = EnumTransfer::NO_TRANSFER;
  CInterface* nextInterface = nullptr;
};
