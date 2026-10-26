/*!
 * \file NEMO_diffusion.hpp
 * \brief Declarations of numerics classes for viscous flux computation.
 * \author S.R. Copeland, W. Maier, C. Garbacz.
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

#include "CNEMONumerics.hpp"

/*!
 * \class CAvgGrad_NEMO
 * \brief Class for computing viscous term using the average of gradients.
 * \ingroup ViscDiscr
 * \author S.R. Copeland, W. Maier, C. Garbacz
 * \version 8.5.0 "Harrier"
 */
class CAvgGradNEMO : public CNEMONumerics {
 private:
  su2double *meanPrimVar, /*!< \brief Mean primitive variables. */
      *meanU, **meanGU, *meanDTdU, *meanDTvedU, *meanDPdU, *meanEve, *meanCvve, *primVarI,
      *primVarJ,                 /*!< \brief Primitives variables at point i and 1. */
      **meanGradPrimVar,         /*!< \brief Mean value of the gradient. */
      *meanDiffusionCoeff,       /*!< \brief Mean value of the species diffusion coefficient. */
      meanLaminarViscosity,      /*!< \brief Mean value of the laminar viscosity. */
      meanEddyViscosity,         /*!< \brief Mean value of the eddy viscosity. */
      meanThermalConductivity,   /*!< \brief Mean value of the thermal conductivity. */
      meanThermalConductivityVe, /*!< \brief Mean value of the vib-el. thermal conductivity. */
      *projFlux,                 /*!< \brief Projection of the viscous fluxes. */
      distIj;                    /*!< \brief Length of the edge and face. */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimension of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] valNPrimVar - Number of primitive variables of the problem.
   * \param[in] valNPrimVarGrad - Number of variables in the primitive variable gradient.
   * \param[in] config - Definition of the particular problem.
   */
  CAvgGradNEMO(unsigned short valNDim, unsigned short valNVar, unsigned short valNPrimVar,
               unsigned short valNPrimVarGrad, CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CAvgGradNEMO(void) override;

  /*!
   * \brief Compute the viscous flow residual using an average of gradients.
   * \param[in] config - Definition of the particular problem.
   */
  ResidualType<> ComputeResidual(const CConfig* config) final;
};

/*!
 * \class CAvgGradCorrected_NEMO
 * \brief Class for computing viscous term using the average of gradients.
 * \ingroup ViscDiscr
 * \author C. Garbacz, W. Maier, S.R. Copeland.
 * \version 8.5.0 "Harrier"
 */
class CAvgGradCorrectedNEMO : public CNEMONumerics {
 private:
  unsigned short nPrimVar, nPrimVarGrad; /*!< \brief Iterators in dimension an variable. */
  su2double *meanPrimVar,                /*!< \brief Mean primitive variables. */
      *primVarI, *primVarJ,              /*!< \brief Primitives variables at point i and 1. */
      **meanGradPrimVar,                 /*!< \brief Mean value of the gradient. */
      *meanEve,                          /*!< \brief Mean value of eve. */
      *meanCvve,                         /*!< \brief Mean value of cvve. */
      edgeVector[MAXNDIM] = {0.0},       /*!< \brief Vector from point i to point j. */
      *meanDiffusionCoeff,               /*!< \brief Mean value of the species diffusion coefficient. */
      meanLaminarViscosity,              /*!< \brief Mean value of the viscosity. */
      meanEddyViscosity,                 /*!< \brief Mean value of the eddy viscosity. */
      meanThermalConductivity,           /*!< \brief Mean value of the thermal conductivity. */
      meanThermalConductivityVe,         /*!< \brief Mean value of the vib-el. thermal conductivity. */
      *projFlux,                         /*!< \brief Projection of the viscous fluxes. */
      distIj;                            /*!< \brief Length of the edge and face. */
  bool implicit;                         /*!< \brief Implicit calculus. */

  su2double* flux = nullptr; /*!< \brief The flux / residual across the edge. */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimension of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] valNPrimVar - Number of primitive variables of the problem.
   * \param[in] valNPrimVarGrad - Number of variables in the primitive variable gradient.
   * \param[in] config - Definition of the particular problem.
   */
  CAvgGradCorrectedNEMO(unsigned short valNDim, unsigned short valNVar, unsigned short valNPrimVar,
                        unsigned short valNPrimVarGrad, CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CAvgGradCorrectedNEMO(void) override;

  /*!
   * \brief Compute the viscous flow residual using an average of gradients.
   * \param[in] config - Definition of the particular problem.
   */
  ResidualType<> ComputeResidual(const CConfig* config) final;
};
