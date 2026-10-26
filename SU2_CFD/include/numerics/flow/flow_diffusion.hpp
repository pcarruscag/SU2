/*!
 * \file flow_diffusion.hpp
 * \brief Declarations of numerics classes for viscous flux computation.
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

#include "../CNumerics.hpp"

/*!
 * \class CAvgGrad_Base
 * \brief A base class for computing viscous terms using an average of gradients.
 * \details This is the base class for the numerics classes that compute the
 * viscous fluxes for the flow solvers (i.e. compressible or incompressible
 * Navier Stokes).  The actual numerics classes derive from this class.
 * This class is used to share functions and variables that are common to all
 * of the flow viscous numerics.  For example, the turbulent stress tensor
 * is computed identically for all three derived classes.
 * \ingroup ViscDiscr
 * \author C. Pederson, A. Bueno, F. Palacios, T. Economon
 */
class CAvgGradBase : public CNumerics {
protected:
  const unsigned short nPrimVar;          /*!< \brief The size of the primitive variable array used in the numerics class. */
  const bool correctGradient;            /*!< \brief Apply a correction to the gradient term */
  bool implicit = false;                  /*!< \brief Implicit calculus. */
  su2double
  heatFluxVector[MAXNDIM] = {0.0},      /*!< \brief Flux of total energy due to molecular and turbulent diffusion */
  *heatFluxJacI = nullptr,             /*!< \brief Jacobian of the molecular + turbulent heat flux vector, projected onto the normal vector. */
  **tauJacobianI = nullptr;             /*!< \brief Jacobian of the viscous + turbulent stress tensor, projected onto the normal vector. */
  su2double *meanPrimVar = nullptr;      /*!< \brief Mean primitive variables. */
  const su2double
  *primVarI = nullptr,
  *primVarJ = nullptr;                   /*!< \brief Primitives variables at point i and j. */
  su2double **meanGradPrimVar = nullptr, /*!< \brief Mean value of the gradient. */
  meanLaminarViscosity,                 /*!< \brief Mean value of the viscosity. */
  meanEddyViscosity,                    /*!< \brief Mean value of the eddy viscosity. */
  meanThermalConductivity,              /*!< \brief Mean value of the thermal conductivity. */
  meanCp,                                /*!< \brief Mean value of the specific heat capacity at constant pressure. */
  meanTurbKe,                           /*!< \brief Mean value of the turbulent kinetic energy. */
  meanTauWall,                           /*!< \brief Mean wall shear stress (wall functions). */
  meanStochVar[3] = {0.0},               /*!< \brief Mean stochastic variables (Stochastic Backscatter Model). */
  tauWallI, tauWallJ,                   /*!< \brief Wall shear stress at point i and j (wall functions). */
  distIj2,                              /*!< \brief Length of the edge and face, squared */
  edgeVector[MAXNDIM] = {0.0};           /*!< \brief Vector from point i to point j. */

  su2double** jacobianI = nullptr;       /*!< \brief The Jacobian w.r.t. point i after computation. */
  su2double** jacobianJ = nullptr;       /*!< \brief The Jacobian w.r.t. point j after computation. */

  /*!
   * \brief Scale the stress tensor using a predefined wall stress.
   *
   * This function requires that the stress tensor already be
   * computed using \ref GetStressTensor
   *
   * \param[in] unitNormal - Unit normal vector.
   * \param[in] tauWall - The wall stress.
   */
  void AddTauWall(const su2double *unitNormal,
                  su2double tauWall);

  /**
   * \brief Calculate the Jacobian of the viscous + turbulent stress tensor
   *
   * This function is intended only for the compressible flow solver.
   * This Jacobian is projected onto the normal vector, so it is of dimension
   * [nDim][nVar]
   *
   * \param[in] valMeanPrimVar - Mean value of the primitive variables.
   * \param[in] laminarViscosity - Value of the laminar viscosity.
   * \param[in] eddyViscosity - Value of the eddy viscosity.
   * \param[in] distIj - Distance between the points.
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   */
  void SetTauJacobian(const su2double* valMeanPrimVar,
                      su2double laminarViscosity,
                      su2double eddyViscosity,
                      su2double distIj,
                      const su2double *valNormal);


  /**
   * \brief Calculate the Jacobian of the viscous and turbulent stress tensor
   *
   * This function is intended only for the incompressible flow solver.
   * This Jacobian is projected onto the normal vector, so it is of dimension
   * [nDim][nVar]
   *
   * \param[in] laminarViscosity - Value of the laminar viscosity.
   * \param[in] eddyViscosity - Value of the eddy viscosity.
   * \param[in] distIj - Distance between the points.
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   */
  void SetIncTauJacobian(su2double laminarViscosity,
                         su2double eddyViscosity,
                         su2double distIj,
                         const su2double *valNormal);

  /*!
   * \brief Compute the projection of the viscous fluxes into a direction.
   *
   * The heat flux vector and the stress tensor must be calculated before
   * calling this function.
   *
   * \param[in] primvar - Primitive variables.
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   */
  void GetViscousProjFlux(const su2double *primvar,
                          const su2double *valNormal);

  /*!
   * \brief TSL-Approximation of Viscous NS Jacobians.
   *
   * The Jacobians of the heat flux vector and the stress tensor must be
   * calculated before calling this function.
   *
   * \param[in] valMeanPrimVar - Mean value of the primitive variables.
   * \param[in] dS - Area of the face between two nodes.
   * \param[in] projViscFlux - Pointer to the projected viscous flux.
   * \param[out] projJacTensorI - Pointer to the projected viscous Jacobian at point i.
   * \param[out] projJacTensorJ - Pointer to the projected viscous Jacobian at point j.
   */
  void GetViscousProjJacs(const su2double *valMeanPrimVar,
                          su2double dS,
                          const su2double *projViscFlux,
                          su2double **projJacTensorI,
                          su2double **projJacTensorJ);

  /*!
   * \brief Apply a correction to the gradient to reduce the truncation error
   *
   * \param[in] valPrimVarI - Primitive variables at point i
   * \param[in] valPrimVarJ - Primitive variables at point j
   * \param[in] valEdgeVector - The vector between points i and j
   * \param[in] valDistIj2 - The distance between points i and j, squared
   * \param[in] valNPrimVar - The number of primitive variables
   */
  void CorrectGradient(su2double** gradPrimVar,
                       const su2double* valPrimVarI,
                       const su2double* valPrimVarJ,
                       const su2double* valEdgeVector,
                       su2double valDistIj2,
                       const unsigned short valNPrimVar);

public:

  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimension of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] valNPrimVar - Number of primitive variables to use.
   * \param[in] correctGrad - Apply a correction to the gradient
   * \param[in] config - Definition of the particular problem.
   */
  CAvgGradBase(unsigned short valNDim, unsigned short valNVar,
                unsigned short valNPrimVar,
                bool correctGrad, const CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CAvgGradBase() override;

  /*!
   * \brief Set the value of the wall shear stress at point i and j (wall functions).
   * \param[in] tauwallI - Value of the wall shear stress at point i.
   * \param[in] tauwallJ - Value of the wall shear stress at point j.
   */
  inline void SetTauWall(su2double tauwallI, su2double tauwallJ) override {
    tauWallI = tauwallI;
    tauWallJ = tauwallJ;
  }

  /*!
   * \brief Calculate the viscous + turbulent stress tensor
   * \param[in] primvar - Primitive variables.
   * \param[in] gradprimvar - Gradient of the primitive variables.
   * \param[in] turbKe - Turbulent kinetic energy
   * \param[in] laminarViscosity - Laminar viscosity.
   * \param[in] eddyViscosity - Eddy viscosity.
   * \param[in] config - Definition of the particular problem.
   */
  void SetStressTensor(const su2double *primvar,
                       const su2double* const *gradprimvar,
                       su2double turbKe,
                       su2double laminarViscosity,
                       su2double eddyViscosity,
                       const CConfig* config);

  /*!
   * \brief Calculate the stochastic contribution to the subgrid stress tensor (Stochastic Backscatter Model)
   * \param[in] config - Definition of the particular problem.
   */
  void SetStochReynStress(const CConfig* config);

  /*!
   * \brief Get a component of the viscous stress tensor.
   *
   * \param[in] iDim - The first index
   * \param[in] jDim - The second index
   * \return The component of the viscous stress tensor at iDim, jDim
   */
  inline su2double GetStressTensor(unsigned short iDim, unsigned short jDim) const { return tau[iDim][jDim];}

  /*!
   * \brief Compute the heat flux due to molecular and turbulent diffusivity
   * \param[in] gradprimvar - Gradient of the primitive variables.
   * \param[in] eddyViscosity - Eddy viscosity.
   * \param[in] thermalConductivity - Thermal Conductivity.
   * \param[in] heatCapacityCp - Heat Capacity at constant pressure.
   */
  void SetHeatFluxVector(const su2double* const* gradprimvar, su2double eddyViscosity,
                         su2double thermalConductivity, su2double heatCapacityCp);

  /*!
   * \brief Get a component of the heat flux vector.
   * \param[in] iDim - The index of the component
   * \return The component of the heat flux vector at iDim
   */
  inline su2double GetHeatFluxVector(unsigned short iDim) const { return heatFluxVector[iDim]; }

};

/*!
 * \class CAvgGrad_Flow
 * \brief Class for computing viscous term using the average of gradients.
 * \ingroup ViscDiscr
 * \author A. Bueno, and F. Palacios
 */
class CAvgGradFlow final : public CAvgGradBase {
public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimension of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] correctGrad - Apply a correction to the gradient
   * \param[in] config - Definition of the particular problem.
   */
  CAvgGradFlow(unsigned short valNDim, unsigned short valNVar,
                bool correctGrad, const CConfig* config);

  /*!
   * \brief Compute the viscous flow residual using an average of gradients.
   * \param[in] config - Definition of the particular problem.
   * \return A lightweight const-view (read-only) of the residual/flux and Jacobians.
   */
  ResidualType<> ComputeResidual(const CConfig* config) override;

  /*!
   * \brief Compute the Jacobian of the heat flux vector
   *
   * This Jacobian is projected onto the normal vector, so it is of
   * dimension nVar.
   *
   * \param[in] valMeanPrimVar - Mean value of the primitive variables.
   * \param[in] val_gradprimvar - Mean value of the gradient of the primitive variables.
   * \param[in] heatCapacityCp - Value of the heat capacity at constant pressure.
   * \param[in] eddyViscosity - Value of the eddy viscosity.
   * \param[in] distIj - Distance between the points.
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   */
  void SetHeatFluxJacobian(const su2double *valMeanPrimVar,
                           su2double heatCapacityCp,
                           su2double thermalConductivity,
                           su2double eddyViscosity,
                           su2double distIj,
                           const su2double *valNormal);
};

/*!
 * \class CAvgGradInc_Flow
 * \brief Class for computing viscous term using an average of gradients.
 * \ingroup ViscDiscr
 * \author A. Bueno, F. Palacios, T. Economon
 */
class CAvgGradIncFlow final : public CAvgGradBase {
private:
  su2double meanThermalConductivity; /*!< \brief Mean value of the effective thermal conductivity. */
  bool energy;                         /*!< \brief computation with the energy equation. */

  /*!
   * \brief Compute the projection of the viscous fluxes into a direction
   *
   * The viscous + turbulent stress tensor must be calculated before calling
   * this function.
   *
   * \param[in] gradprimvar - Gradient of the primitive variables.
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   * \param[in] thermalConductivity - Thermal conductivity.
   */
  void GetViscousIncProjFlux(const su2double* const *gradprimvar,
                             const su2double *valNormal,
                             su2double thermalConductivity);

  /*!
   * \brief Compute the projection of the viscous Jacobian matrices.
   *
   * The Jacobian of the stress tensor must be calculated before calling
   * this function.
   *
   * \param[in] dS - Area of the face between two nodes.
   * \param[out] projJacTensorI - Pointer to the projected viscous Jacobian at point i.
   * \param[out] projJacTensorJ - Pointer to the projected viscous Jacobian at point j.
   */
  void GetViscousIncProjJacs(su2double dS,
                             su2double **projJacTensorI,
                             su2double **projJacTensorJ);

public:

  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimension of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] correctGrad - Apply a correction to the gradient
   * \param[in] config - Definition of the particular problem.
   */
  CAvgGradIncFlow(unsigned short valNDim, unsigned short valNVar,
                   bool correctGrad, const CConfig* config);

  /*!
   * \brief Compute the viscous flow residual using an average of gradients.
   * \param[in] config - Definition of the particular problem.
   * \return A lightweight const-view (read-only) of the residual/flux and Jacobians.
   */
  ResidualType<> ComputeResidual(const CConfig* config) override;

};


/*!
 * \class CGeneralAvgGrad_Flow
 * \brief Class for computing viscous term using the average of gradients.
 * \ingroup ViscDiscr
 * \author M.Pini, S. Vitale
 */
class CGeneralAvgGradFlow final : public CAvgGradBase {
private:
  su2double meanSecVar[2];  /*!< \brief Mean secondary variables. */

  /*!
   * \brief Compute the Jacobian of the heat flux vector
   *
   * This Jacobian is projected onto the normal vector, so it is of
   * dimension nVar.
   *
   * \param[in] valMeanPrimVar - Mean value of the primitive variables.
   * \param[in] valMeanSecVar - Mean value of the secondary variables.
   * \param[in] eddyViscosity - Value of the eddy viscosity.
   * \param[in] thermalConductivity - Value of the thermal conductivity.
   * \param[in] heatCapacityCp - Value of the specific heat at constant pressure.
   * \param[in] distIj - Distance between the points.
   */
  void SetHeatFluxJacobian(const su2double *valMeanPrimVar,
                           const su2double *valMeanSecVar,
                           su2double eddyViscosity,
                           su2double thermalConductivity,
                           su2double heatCapacityCp,
                           su2double distIj);

public:

  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimension of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] correctGrad - Apply a correction to the gradient
   * \param[in] config - Definition of the particular problem.
   */
  CGeneralAvgGradFlow(unsigned short valNDim, unsigned short valNVar, bool correctGrad, const CConfig* config);

  /*!
   * \brief Compute the viscous flow residual using an average of gradients.
   * \param[in] config - Definition of the particular problem.
   * \return A lightweight const-view (read-only) of the residual/flux and Jacobians.
   */
  ResidualType<> ComputeResidual(const CConfig* config) override;

};
