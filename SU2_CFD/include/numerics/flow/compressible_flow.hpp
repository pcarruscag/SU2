/*!
 * \file compressible_flow.hpp
 * \brief Projected fluxes, Jacobians and characteristic matrices of compressible flow for a general fluid
 *        model, used by the characteristic-based boundaries and the real-gas flux kernels.
 * \author F. Palacios, T. Economon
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

#include "../../../../Common/include/basic_types/datatype_structure.hpp"

class CFluidModel;

/*!
 * \namespace CompressibleFlow
 * \brief Functions of the compressible flow state for a general fluid model (chi = dp/drho at constant volume
 *        specific energy, kappa = dp/d(rho e) at constant density). They depend only on their arguments.
 */
namespace CompressibleFlow {

/*!
 * \brief Compute the projected inviscid flux vector.
 * \param[in] nDim - Number of dimensions.
 * \param[in] density - Pointer to the density.
 * \param[in] velocity - Pointer to the velocity.
 * \param[in] pressure - Pointer to the pressure.
 * \param[in] enthalpy - Pointer to the enthalpy.
 * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
 * \param[out] projFlux - Pointer to the projected flux.
 */
void GetInviscidProjFlux(unsigned short nDim, const su2double* density, const su2double* velocity,
                         const su2double* pressure, const su2double* enthalpy, const su2double* valNormal,
                         su2double* projFlux);

/*!
 * \brief Compute the projection of the inviscid Jacobian matrices (computed passively, without AD).
 * \param[in] nDim - Number of dimensions.
 * \param[in] velocity - Pointer to the velocity.
 * \param[in] valEnthalphy - Pointer to the enthalpy.
 * \param[in] chi - Pointer to chi.
 * \param[in] kappa - Pointer to kappa.
 * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
 * \param[in] scale - Scale of the projection.
 * \param[out] projJacTensor - Pointer to the projected inviscid Jacobian.
 */
void GetInviscidProjJac(unsigned short nDim, const su2double* velocity, const su2double* valEnthalphy,
                        const su2double* chi, const su2double* kappa, const su2double* valNormal, su2double scale,
                        su2double** projJacTensor);

/*!
 * \brief Computation of the matrix P, this matrix diagonalizes the conservative Jacobians in the form
 *        $P^{-1}(A.Normal)P=Lambda$.
 * \param[in] nDim - Number of dimensions.
 * \param[in] density - Pointer to the density.
 * \param[in] velocity - Pointer to the velocity.
 * \param[in] soundspeed - Pointer to the sound speed.
 * \param[in] enthalpy - Pointer to the enthalpy.
 * \param[in] chi - Pointer to chi.
 * \param[in] kappa - Pointer to kappa.
 * \param[in] valNormal - Unit normal vector.
 * \param[out] pTensor - Pointer to the P matrix.
 */
void GetPMatrix(unsigned short nDim, const su2double* density, const su2double* velocity, const su2double* soundspeed,
                const su2double* enthalpy, const su2double* chi, const su2double* kappa, const su2double* valNormal,
                su2double** pTensor);

/*!
 * \brief Computation of the matrix P^{-1} (see GetPMatrix).
 * \param[in] nDim - Number of dimensions.
 * \param[out] invpTensor - Pointer to inverse of the P matrix.
 * \param[in] density - Pointer to the density.
 * \param[in] velocity - Pointer to the velocity.
 * \param[in] soundspeed - Pointer to the sound speed.
 * \param[in] chi - Pointer to chi.
 * \param[in] kappa - Pointer to kappa.
 * \param[in] valNormal - Unit normal vector.
 */
void GetPMatrixInv(unsigned short nDim, su2double** invpTensor, const su2double* density, const su2double* velocity,
                   const su2double* soundspeed, const su2double* chi, const su2double* kappa,
                   const su2double* valNormal);

/*!
 * \brief Computation of the matrix R (from characteristic to primitive variable jumps) of the Giles boundaries.
 * \param[in] nDim - Number of dimensions.
 * \param[in] soundspeed - Value of the sound speed.
 * \param[in] density - Value of the density.
 * \param[out] rMatrix - Pointer to the R matrix.
 */
void GetRMatrix(unsigned short nDim, su2double soundspeed, su2double density, su2double** rMatrix);

/*!
 * \brief Computation of the residual Jacobian matrix of the Giles (non-reflecting) inflow boundary, and its inverse.
 * \param[in] nDim - Number of dimensions.
 * \param[in] fluidModel - Fluid model, used for the derivatives of enthalpy and entropy.
 * \param[in] pressure - Value of the pressure.
 * \param[in] density - Value of the density.
 * \param[in] turboVel - Velocity in the turbomachinery frame.
 * \param[in] alphaInBC - Flow angle of the boundary condition.
 * \param[in] gammaInBC - Second flow angle of the boundary condition (3D).
 * \param[out] rC - Residual Jacobian matrix.
 * \param[out] rCInv - Inverse of the residual Jacobian matrix.
 */
void ComputeResJacobianGiles(unsigned short nDim, CFluidModel* fluidModel, su2double pressure, su2double density,
                             const su2double* turboVel, su2double alphaInBC, su2double gammaInBC, su2double** rC,
                             su2double** rCInv);

/*!
 * \brief Characteristic variable jump of a primitive variable jump (inverse of GetRMatrix).
 * \param[in] nDim - Number of dimensions.
 * \param[in] soundspeed - Value of the sound speed.
 * \param[in] density - Value of the density.
 * \param[in] deltaPrim - Primitive variable jump (drho, dV, dp).
 * \param[out] deltaChar - Characteristic variable jump.
 */
void GetCharJump(unsigned short nDim, su2double soundspeed, su2double density, const su2double* deltaPrim,
                 su2double* deltaChar);

}  // namespace CompressibleFlow
