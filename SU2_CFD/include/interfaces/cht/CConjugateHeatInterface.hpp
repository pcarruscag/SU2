/*!
 * \file CConjugateHeatInterface.hpp
 * \brief Declaration and inlines of the class to transfer temperature and heatflux
 *        density for conjugate heat interfaces between structure and fluid zones.
 * \author O. Burghardt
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
 * \brief Fluid-heat interface (and v.v.).
 * \ingroup Interfaces
 */
class CConjugateHeatInterface : public CInterface {
  su2double contactResistance = 0; /*!<\brief Contact resistance value of the current inerface. */
public:
  /*!
   * \brief Constructor of the class.
   */
  CConjugateHeatInterface(void);

  /*!
   * \overload
   * \param[in] valNVar - Number of variables that need to be transferred.
   */
  CConjugateHeatInterface(unsigned short valNVar, unsigned short nConst);

  /*!
   * \brief Retrieve the variable that will be sent from donor mesh to target mesh.
   * \param[in] donorSolution - Solution from the donor mesh.
   * \param[in] donorGeometry - Geometry of the donor mesh.
   * \param[in] donorConfig - Definition of the problem at the donor mesh.
   * \param[in] markerDonor - Index of the donor marker.
   * \param[in] vertexDonor - Index of the donor vertex.
   * \param[in] pointDonor - Index of the donor point.
   */
  void GetDonorVariable(CSolver *donorSolution, CGeometry *donorGeometry, const CConfig *donorConfig,
                         unsigned long markerDonor, unsigned long vertexDonor, unsigned long pointDonor) override;

  /*!
   * \brief Set the variable that has been received from the target mesh into the target mesh.
   * \param[in] targetSolution - Solution from the target mesh.
   * \param[in] targetGeometry - Geometry of the target mesh.
   * \param[in] targetConfig - Definition of the problem at the target mesh.
   * \param[in] markerTarget - Index of the target marker.
   * \param[in] vertexTarget - Index of the target vertex.
   * \param[in] pointTarget - Index of the target point.
   */
  void SetTargetVariable(CSolver *targetSolution, CGeometry *targetGeometry, const CConfig *targetConfig,
                          unsigned long markerTarget, unsigned long vertexTarget, unsigned long pointTarget) override;
  
  /*!
   * \brief Set the contact resistance value for the solid-to-solid heat transfer interface.
   * \param[in] valContactResistance - Contact resistance value in m^2/W
   */
  void SetContactResistance(su2double valContactResistance) override { contactResistance = valContactResistance; }
};
