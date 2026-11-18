/*!
 * \file incompressible_flow.hpp
 * \brief Thermodynamic helpers of incompressible flow shared by the solver and the flux kernels.
 * \author P. Gomes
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

#include "../../variables/CIncEulerVariable.hpp"
#include "../../fluid/CFluidModel.hpp"

namespace IncompressibleFlow {

/*!
 * \brief Recompute the temperature and density from the (reconstructed) enthalpy and scalars of
 *        multicomponent fluids, in a thermodynamically consistent way.
 * \param[in,out] fluidModel - The fluid model.
 * \param[in] nDim - Number of physical dimensions.
 * \param[in] scalar - Scalar (species) variables.
 * \param[in,out] primitive - Primitive variables.
 * \return Whether the evaluation of the fluid state failed.
 */
inline bool ConsistentExtrapolation(CFluidModel* fluidModel, unsigned short nDim, const su2double* scalar,
                                    su2double* primitive) {
  const CIncEulerVariable::CIndices<unsigned short> primIdx(nDim, 0);
  const su2double enthalpy = primitive[primIdx.Enthalpy()];
  fluidModel->SetTemperatureGuess(primitive[primIdx.Temperature()]);
  fluidModel->SetTDStateH(enthalpy, scalar);

  primitive[primIdx.Temperature()] = fluidModel->GetTemperature();
  primitive[primIdx.Density()] = fluidModel->GetDensity();

  return fluidModel->GetTemperatureIterationFailed();
}

}  // namespace IncompressibleFlow
