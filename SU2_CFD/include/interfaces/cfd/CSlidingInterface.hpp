/*!
 * \file CSlidingInterface.hpp
 * \brief Declaration and inlines of the class to transfer conservative variables
 *        from a generic zone into another
 * \author G. Gori Politecnico di Milano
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

/*!
 * \brief Fluid-fluid interface.
 * \ingroup Interfaces
 */
class CSlidingInterface : public CInterface {
 public:
  /*!
   * \overload
   * \param[in] valNVar - Number of variables that need to be transferred.
   */
  CSlidingInterface(unsigned short valNVar, unsigned short nConst);

  /*!
   * \brief Retrieve the variable that will be sent from donor mesh to target mesh.
   * \param[in] donorSolution - Solution from the donor mesh.
   * \param[in] donorGeometry - Geometry of the donor mesh.
   * \param[in] donorConfig - Definition of the problem at the donor mesh.
   * \param[in] markerDonor - Index of the donor marker.
   * \param[in] vertexDonor - Index of the donor vertex.
   * \param[in] pointDonor - Index of the donor point.
   */
  void GetDonorVariable(CSolver* donorSolution, CGeometry* donorGeometry, const CConfig* donorConfig,
                        unsigned long markerDonor, unsigned long vertexDonor, unsigned long pointDonor) override;

  /*!
   * \brief Rotate the velocity if rotating frame is applied.
   * \param[in] donorConfig - Definition of the problem at the donor mesh.
   * \param[in] donorGeometry - Geometry of the donor mesh.
   * \param[in] targetConfig - Definition of the problem at the target mesh.
   * \param[in] targetGeometry - Geometry of the target mesh.
   */
  void GetDonorVelocityRotatingFrame(const CConfig* donorConfig, CGeometry* donorGeometry, const CConfig* targetConfig,
                                     CGeometry* targetGeometry) override;

  /*!
   * \brief A virtual member, initializes the target variable for sliding mesh.
   * \param[in] targetSolution - Solution from the target mesh.
   * \param[in] markerTarget - Index of the target marker.
   * \param[in] vertexTarget - Index of the target vertex.
   * \param[in] nDonorPoints - Number of donor points.
   */
  void InitializeTargetVariable(CSolver* targetSolution, unsigned long markerTarget, unsigned long vertexTarget,
                                unsigned short nDonorPoints) override;

  /*!
   * \brief Recovers the target variable from the buffer of su2doubles that was broadcasted.
   * \param[in] bcastVariable - Broadcast variable.
   * \param[in] donorCoeff - value of the donor coefficient.
   */
  inline void RecoverTargetVariable(const su2double* bcastVariable, su2double donorCoeff) override {
    for (auto iVar = 0u; iVar < nVar; iVar++) targetVariable[iVar] = bcastVariable[iVar];
    targetVariable[nVar] = donorCoeff;
  }

  /*!
   * \brief Set the variable that has been received from the target mesh into the target mesh.
   * \param[in] targetSolution - Solution from the target mesh.
   * \param[in] targetGeometry - Geometry of the target mesh.
   * \param[in] targetConfig - Definition of the problem at the target mesh.
   * \param[in] markerTarget - Index of the target marker.
   * \param[in] vertexTarget - Index of the target vertex.
   * \param[in] pointTarget - Index of the target point.
   */
  void SetTargetVariable(CSolver* targetSolution, CGeometry* targetGeometry, const CConfig* targetConfig,
                         unsigned long markerTarget, unsigned long vertexTarget, unsigned long pointTarget) override;
};
