/*!
 * \file CDiscAdjFlowTractionInterface.hpp
 * \brief Declaration and inlines of the class to transfer flow tractions
 *        from a fluid zone into a structural zone in a discrete adjoint simulation.
 * \author Ruben Sanchez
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

#include "CFlowTractionInterface.hpp"

/*!
 * \brief Fluid-structure interface (forces or tractions) for discrete adjoint problems.
 * \note This is a small specialization of CFlowTractionInterface that ommits load ramping.
 * \ingroup Interfaces
 */
class CDiscAdjFlowTractionInterface : public CFlowTractionInterface {
public:
  /*!
   * \overload
   * \param[in] valNVar - Number of variables that need to be transferred.
   * \param[in] config - Definition of the particular problem.
   */
  CDiscAdjFlowTractionInterface(unsigned short valNVar, unsigned short nConst,
                                const CConfig *config, bool conservative);

  /*!
   * \brief Retrieve some constants needed for the calculations.
   * \param[in] donorSolution - Solution from the donor mesh.
   * \param[in] targetSolution - Solution from the target mesh.
   * \param[in] donorGeometry - Geometry of the donor mesh.
   * \param[in] targetGeometry - Geometry of the target mesh.
   * \param[in] donorConfig - Definition of the problem at the donor mesh.
   * \param[in] targetConfig - Definition of the problem at the target mesh.
   */
  void GetPhysicalConstants(CSolver *donorSolution, CSolver *targetSolution,
                             CGeometry *donorGeometry, CGeometry *targetGeometry,
                             const CConfig *donorConfig, const CConfig *targetConfig) override;

};
