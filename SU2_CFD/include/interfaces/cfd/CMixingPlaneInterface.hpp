/*!
 * \file CMixingPlaneInterface.cpp
 * \brief Declaration and inlines of the class to transfer average variables
 *        needed for MixingPlane computation from a generic zone into another one.
 * \author S. Vitale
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

#include "../CInterface.hpp"
#include "../../../Common/include/containers/C2DContainer.hpp"

/*!
 * \brief Mixing plane interface for turbomachinery.
 * \ingroup Interfaces
 */
class CMixingPlaneInterface : public CInterface {
 public:
  unsigned short nMixingVars;
  /*!
   * \overload
   * \param[in] valNVar - Number of variables that need to be transferred.
   */
  CMixingPlaneInterface(unsigned short valNVar, unsigned short nConst);

  /*!
   * \brief Initialize quantities for spanwise sections for interpolation.
   * \param[in] donorConfig - Definition of the problem at the donor mesh.
   * \param[in] targetConfig - Definition of the problem at the target mesh.
   */
  void SetSpanWiseLevels(const CConfig* donorConfig, const CConfig* targetConfig) override;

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
  void BroadcastDataMixingPlane(const CInterpolator& interpolator, CSolver* donorSolution, CSolver* targetSolution,
                                CGeometry* donorGeometry, CGeometry* targetGeometry, const CConfig* donorConfig,
                                const CConfig* targetConfig) override;

  /*!
   * \brief Retrieve the variable that will be sent from donor mesh to target mesh.
   * \param[in] donorSolution - Solution from the donor mesh.
   * \param[in] donorGeometry - Geometry of the donor mesh.
   * \param[in] donorConfig - Definition of the problem at the donor mesh.
   * \param[in] markerDonor - Index of the donor marker.
   * \param[in] Vertex_Donor - Index of the donor vertex.
   * \param[in] pointDonor - Index of the donor point.
   */
  void GetDonorVariable(CSolver* donorSolution, CGeometry* donorGeometry, const CConfig* donorConfig,
                        unsigned long markerDonor, unsigned long valSpan, unsigned long pointDonor) override;

  /*!
   * \brief Set the variable that has been received from the target mesh into the target mesh.
   * \param[in] targetSolution - Solution from the target mesh.
   * \param[in] targetGeometry - Geometry of the target mesh.
   * \param[in] targetConfig - Definition of the problem at the target mesh.
   * \param[in] markerTarget - Index of the target marker.
   * \param[in] Vertex_Target - Index of the target vertex.
   * \param[in] pointTarget - Index of the target point.
   */
  void SetTargetVariable(CSolver* targetSolution, CGeometry* targetGeometry, const CConfig* targetConfig,
                         unsigned long markerTarget, unsigned long valSpan, unsigned long pointTarget) override;

  inline void RecoverTargetSpanEndwall(const su2activevector& bcastVariable, unsigned long iSpan) override {
    for (auto iVar = 0u; iVar < nMixingVars; iVar++) {
      targetVariable[iVar] = bcastVariable[iSpan * nMixingVars + iVar];
    }
  }

  inline void RecoverTargetSpan(const su2activevector& bcastVariable, unsigned long iSpan,
                                su2double donorCoeff) override {
    for (auto iVar = 0u; iVar < nMixingVars; iVar++) {
      targetVariable[iVar] = (1 - donorCoeff) * bcastVariable[iSpan * nMixingVars + iVar] +
                             donorCoeff * bcastVariable[(iSpan + 1) * nMixingVars + iVar];
    }
  }
};
