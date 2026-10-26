/*!
 * \file CSingleGridIntegration.hpp
 * \brief Declaration of class for numerical integration of fine grid-only problems.
 * \author A. Bueno.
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

#include "CIntegration.hpp"

/*!
 * \class CSingleGridIntegration
 * \ingroup Drivers
 * \brief Class for numerical integration of fine grid-only problems (e.g. turbulence).
 * \author A. Bueno.
 */
class CSingleGridIntegration final : public CIntegration {
private:
  /*!
   * \brief Restrict solution from fine grid to a coarse grid.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   * \param[in] solFine - Pointer to the solution on the fine grid.
   * \param[out] solCoarse - Pointer to the solution on the coarse grid.
   * \param[in] geoFine - Geometrical definition of the fine grid.
   * \param[in] geoCoarse - Geometrical definition of the coarse grid.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] InclSharedDomain - Include the shared domain in the interpolation.
   */
  void SetRestrictedSolution(unsigned short runTimeEqSystem, CSolver *solFine, CSolver *solCoarse,
                              CGeometry *geoFine, CGeometry *geoCoarse, CConfig *config);

  /*!
   * \brief Restrict solution from fine grid to a coarse grid.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   * \param[in] solFine - Pointer to the solution on the fine grid.
   * \param[out] solCoarse - Pointer to the solution on the coarse grid.
   * \param[in] geoFine - Geometrical definition of the fine grid.
   * \param[in] geoCoarse - Geometrical definition of the coarse grid.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iMesh - Index of the mesh in multigrid computations.
   * \param[in] InclSharedDomain - Include the shared domain in the interpolation.
   */
  void SetRestrictedEddyVisc(unsigned short runTimeEqSystem, CSolver *solFine, CSolver *solCoarse,
                              CGeometry *geoFine, CGeometry *geoCoarse, CConfig *config);

public:
  /*!
   * \brief Constructor of the class.
   */
  CSingleGridIntegration();

  /*!
   * \brief Do the numerical integration (implicit) of the turbulence solver.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] solverContainer - Container vector with all the solutions.
   * \param[in] numericsContainer - Description of the numerical method (the way in which the equations are solved).
   * \param[in] config - Definition of the particular problem.
   * \param[in] runTimeEqSystem - System of equations which is going to be solved.
   */
  void SingleGridIteration(CGeometry ****geometry, CSolver *****solverContainer,
                            CNumerics ******numericsContainer, CConfig **config,
                            unsigned short runTimeEqSystem, unsigned short iZone, unsigned short iInst) override;

};
