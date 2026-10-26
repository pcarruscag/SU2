/*!
 * \file CGaussVariable.hpp
 * \brief Light-weight class to store Gaussian point information.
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

#include "../../containers/C2DContainer.hpp"

/*!
 * \class CGaussVariable
 * \ingroup FemAlgos
 * \brief Main class for defining the gaussian points.
 * \version 8.5.0 "Harrier"
 */
class CGaussVariable {
 protected:
  su2activematrix gradNiRef; /*!< \brief Gradient of the shape functions N[i] wrt the reference configuration. */
  su2activematrix gradNiCur; /*!< \brief Gradient of the shape functions N[i] wrt the current configuration. */
  su2activevector ni;        /*!< \brief Shape functions N[i] at the gaussian point. */
  su2double jacRef = 0.0; /*!< \brief Element Jacobian evaluated at this Gauss Point wrt the reference configuration. */
  su2double jacCur = 0.0; /*!< \brief Element Jacobian evaluated at this Gauss Point wrt the current configuration. */
  unsigned short iGaussPoint = 0; /*!< \brief Identifier of the Gauss point considered. */

 public:
  /*!
   * \brief Deleted default constructor as this class does not allow resizing once created.
   */
  CGaussVariable() = delete;

  /*!
   * \brief Class constructor
   * \param[in] iGauss - ID of the Gaussian Point
   * \param[in] nDim - Number of dimensions of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CGaussVariable(unsigned short iGauss, unsigned short nDim, unsigned short nNodes)
      : jacRef(0.0), jacCur(0.0), iGaussPoint(iGauss) {
    /* --- For the structural mechanics solver the dimensions (nNodes x nDim) are sufficient.
     * For the Sobolev smoothing solver dimensions (nNodes x (nDim+1)) are necessary
     * when working on a curved design surface embedded in 3D. ---*/
    gradNiRef.resize(nNodes, nDim + 1) = su2double(0.0);
    gradNiCur = gradNiRef;

    ni.resize(nNodes) = su2double(0.0);
  }

  /*!
   * \brief Destructor of the class.
   */
  ~CGaussVariable(void) = default;

  inline void SetGradNiRef(su2double gradNiXj, unsigned short iDim, unsigned short valNi) {
    gradNiRef(valNi, iDim) = gradNiXj;
  }

  inline void SetGradNiCur(su2double gradNiXj, unsigned short iDim, unsigned short valNi) {
    gradNiCur(valNi, iDim) = gradNiXj;
  }

  inline void SetNi(su2double shapeNi, unsigned short valNi) { ni(valNi) = shapeNi; }

  inline void SetJacRef(su2double jx) { jacRef = jx; }

  inline void SetJacCur(su2double jx) { jacCur = jx; }

  inline su2double GetGradNiRef(unsigned short valNi, unsigned short iDim) const { return gradNiRef(valNi, iDim); }

  inline su2double GetGradNiCur(unsigned short valNi, unsigned short iDim) const { return gradNiCur(valNi, iDim); }

  inline su2double GetNi(unsigned short valNi) const { return ni(valNi); }

  inline su2double GetJacRef(void) const { return jacRef; }

  inline su2double GetJacCur(void) const { return jacCur; }

  inline unsigned short GetIGauss(void) const { return iGaussPoint; }
};
