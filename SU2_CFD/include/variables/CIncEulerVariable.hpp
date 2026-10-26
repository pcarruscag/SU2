/*!
 * \file CIncEulerVariable.hpp
 * \brief Class for defining the variables of the incompressible Euler solver.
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

#include <limits>
#include "CFlowVariable.hpp"

/*!
 * \class CIncEulerVariable
 * \brief Class for defining the variables of the incompressible Euler solver.
 * \note Primitive variables (P, vx, vy, vz, T, rho, h, beta, lamMu, EddyMu, Kt_eff, Cp, Cv)
 * \note Gradients of primitives (P, vx, vy, vz, T, rho, h)
 * \ingroup Euler_Equations
 * \author F. Palacios, T. Economon, T. Albring
 */
class CIncEulerVariable : public CFlowVariable {
 public:
  static constexpr size_t MAXNVAR = 13;

  template <class IndexType>
  struct CIndices {
    const IndexType nDim;
    CIndices(IndexType ndim, IndexType) : nDim(ndim) {}
    inline IndexType NDim() const { return nDim; }
    inline IndexType NSpecies() const { return 0; }
    inline IndexType Pressure() const { return 0; }
    inline IndexType Velocity() const { return 1; }
    inline IndexType Temperature() const { return nDim + 1; }
    inline IndexType Density() const { return nDim + 2; }
    inline IndexType Enthalpy() const { return nDim + 3; }
    inline IndexType Beta() const { return nDim + 4; }
    inline IndexType SoundSpeed() const { return Beta(); }
    inline IndexType LaminarViscosity() const { return nDim + 5; }
    inline IndexType EddyViscosity() const { return nDim + 6; }
    inline IndexType ThermalConductivity() const { return nDim + 7; }
    inline IndexType CpTotal() const { return nDim + 8; }
    inline IndexType CvTotal() const { return nDim + 9; }

    /*--- For compatible interface with NEMO. ---*/
    inline IndexType SpeciesDensities() const { return std::numeric_limits<IndexType>::max(); }
    inline IndexType TemperatureVe() const { return std::numeric_limits<IndexType>::max(); }
  };

 protected:
  const CIndices<unsigned long> indices;

  VectorType
      streamwisePeriodicRecoveredPressure, /*!< \brief Recovered/Physical pressure [Pa] for streamwise periodic flow. */
      streamwisePeriodicRecoveredTemperature; /*!< \brief Recovered/Physical temperature [K] for streamwise periodic
                                                 flow. */
  VectorType densityTimeN,                    /*!< \brief Density at time n for dual-time stepping. */
      densityTimeN1;                          /*!< \brief Density at time n-1 for dual-time stepping. */
  su2double temperatureLimits[2];             /*!< \brief Temperature limits [K]. */

  using BoolVectorType = C2DContainer<unsigned long, bool, StorageType::COLUMN_MAJOR, 64, DYNAMIC_SIZE, 1>;
  BoolVectorType strongBC; /*!< \brief Flag for boundary conditions to indicate if a strong BC has been applied,
                              currently only used to keep track of farfield.  */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] pressure - value of the pressure.
   * \param[in] velocity - Value of the flow velocity (initialization value).
   * \param[in] enthalpy - Value of the enthalpy (initialization value).
   * \param[in] npoint - Number of points/nodes/vertices in the domain.
   * \param[in] ndim - Number of dimensions of the problem.
   * \param[in] nvar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */

  CIncEulerVariable(su2double pressure, const su2double* velocity, su2double enthalpy, unsigned long npoint,
                    unsigned long ndim, unsigned long nvar, const CConfig* config);

  /*!
   * \brief Set the value of the pressure.
   * \param[in] iPoint - Point index.
   */
  inline void SetPressure(unsigned long iPoint) final { primitive(iPoint, indices.Pressure()) = solution(iPoint, 0); }

  /*!
   * \brief Set the value of the density for the incompressible flows.
   * \param[in] iPoint - Point index.
   */
  inline bool SetDensity(unsigned long iPoint, su2double density) final {
    primitive(iPoint, indices.Density()) = density;
    return density <= 0.0;
  }

  /*!
   * \brief Set the value of the density for the incompressible flows.
   * \param[in] iPoint - Point index.
   */
  inline void SetVelocity(unsigned long iPoint) final {
    velocity2(iPoint) = 0.0;
    for (unsigned long iDim = 0; iDim < nDim; iDim++) {
      primitive(iPoint, iDim + indices.Velocity()) = solution(iPoint, iDim + 1);
      velocity2(iPoint) += pow(primitive(iPoint, iDim + indices.Velocity()), 2);
    }
  }

  /*!
   * \brief Set the value of the temperature for incompressible flows with energy equation.
   * \param[in] iPoint - Point index.
   */
  inline bool SetTemperature(unsigned long iPoint, su2double temperature, const su2double* tempLimits) {
    primitive(iPoint, indices.Temperature()) = temperature;
    return (temperature <= tempLimits[0]) || (temperature >= tempLimits[1]);
  }

  /*!
   * \brief Set the value of the enthalpy for incompressible flows with energy equation.
   * \param[in] iPoint - Point index.
   */
  inline void SetEnthalpy(unsigned long iPoint, su2double enthalpy) {
    primitive(iPoint, indices.Enthalpy()) = enthalpy;
  }

  /*!
   * \brief Set the value of the beta coeffient for incompressible flows.
   * \param[in] iPoint - Point index.
   */
  inline void SetBetaInc2(unsigned long iPoint, su2double betainc2) final {
    primitive(iPoint, indices.Beta()) = betainc2;
  }

  /*!
   * \brief Get the flow pressure.
   * \return Value of the flow pressure.
   */
  inline su2double GetPressure(unsigned long iPoint) const final { return primitive(iPoint, indices.Pressure()); }

  /*!
   * \brief Get the value of beta squared for the incompressible flow
   * \return Value of beta squared.
   */
  inline su2double GetBetaInc2(unsigned long iPoint) const final { return primitive(iPoint, indices.Beta()); }

  /*!
   * \brief Get the density of the flow.
   * \return Value of the density of the flow.
   */
  inline su2double GetDensity(unsigned long iPoint) const final { return primitive(iPoint, indices.Density()); }

  /*!
   * \brief Get the temperature of the flow.
   * \return Value of the temperature of the flow.
   */
  inline su2double GetTemperature(unsigned long iPoint) const final { return primitive(iPoint, indices.Temperature()); }

  /*!
   * \brief Get the enthalpy of the flow.
   * \return Value of the enthalpy of the flow.
   */
  inline su2double GetEnthalpy(unsigned long iPoint) const final { return primitive(iPoint, indices.Enthalpy()); }

  /*!
   * \brief Get the velocity of the flow.
   * \param[in] iDim - Index of the dimension.
   * \return Value of the velocity for the dimension <i>iDim</i>.
   */
  inline su2double GetVelocity(unsigned long iPoint, unsigned long iDim) const final {
    return primitive(iPoint, iDim + indices.Velocity());
  }

  /*!
   * \brief Get the velocity gradient.
   * \return Value of the velocity gradient.
   */
  inline CMatrixView<const su2double> GetVelocityGradient(unsigned long iPoint) const final {
    return gradientPrimitive(iPoint, indices.Velocity());
  }

  /*!
   * \brief Get the projected velocity in a unitary vector direction (compressible solver).
   * \param[in] valVector - Direction of projection.
   * \return Value of the projected velocity.
   */
  inline su2double GetProjVel(unsigned long iPoint, const su2double* valVector) const final {
    su2double projVel = 0.0;
    for (unsigned long iDim = 0; iDim < nDim; iDim++)
      projVel += primitive(iPoint, iDim + indices.Velocity()) * valVector[iDim];
    return projVel;
  }

  /*!
   * \brief Set the velocity vector from the old solution.
   * \param[in] velocity - Pointer to the velocity.
   */
  inline void SetVelocityOld(unsigned long iPoint, const su2double* velocity) final {
    for (unsigned long iDim = 0; iDim < nDim; iDim++) solutionOld(iPoint, iDim + 1) = velocity[iDim];
  }

  /*!
   * \brief Set the momentum part of the truncation error to zero.
   * \param[in] iPoint - Point index.
   */
  inline void SetVelResTruncErrorZero(unsigned long iPoint) final {
    for (unsigned long iDim = 0; iDim < nDim; iDim++) resTruncError(iPoint, iDim + 1) = 0.0;
  }

  /*!
   * \brief Set all the primitive variables for incompressible flows.
   */
  bool SetPrimVar(unsigned long iPoint, CFluidModel* fluidModel) final;

  /*!
   * \brief Set the specific heat Cp.
   */
  inline void SetSpecificHeatCp(unsigned long iPoint, su2double cp) final { primitive(iPoint, indices.CpTotal()) = cp; }

  /*!
   * \brief Set the specific heat Cv.
   */
  inline void SetSpecificHeatCv(unsigned long iPoint, su2double cv) final { primitive(iPoint, indices.CvTotal()) = cv; }

  /*!
   * \brief Get the specific heat at constant P of the flow.
   * \return Value of the specific heat at constant P of the flow.
   */
  inline su2double GetSpecificHeatCp(unsigned long iPoint) const final { return primitive(iPoint, indices.CpTotal()); }

  /*!
   * \brief Get the specific heat at constant V of the flow.
   * \return Value of the specific heat at constant V of the flow.
   */
  inline su2double GetSpecificHeatCv(unsigned long iPoint) const final { return primitive(iPoint, indices.CvTotal()); }

  /*!
   * \brief Set the recovered pressure for streamwise periodic flow.
   * \param[in] iPoint - Point index.
   * \param[in] pressure - pressure value.
   */
  inline void SetStreamwisePeriodicRecoveredPressure(unsigned long iPoint, su2double pressure) final {
    streamwisePeriodicRecoveredPressure(iPoint) = pressure;
  }

  /*!
   * \brief Get the recovered pressure for streamwise periodic flow.
   * \param[in] iPoint - Point index.
   * \return Recovered/Physical pressure for streamwise periodic flow.
   */
  inline su2double GetStreamwisePeriodicRecoveredPressure(unsigned long iPoint) const final {
    return streamwisePeriodicRecoveredPressure(iPoint);
  }

  /*!
   * \brief Set the recovered temperature for streamwise periodic flow.
   * \param[in] iPoint - Point index.
   * \param[in] temperature - temperature value.
   */
  inline void SetStreamwisePeriodicRecoveredTemperature(unsigned long iPoint, su2double temperature) final {
    streamwisePeriodicRecoveredTemperature(iPoint) = temperature;
  }

  /*!
   * \brief Get the recovered temperature for streamwise periodic flow.
   * \param[in] iPoint - Point index.
   * \return Recovered/Physical temperature for streamwise periodic flow.
   */
  inline su2double GetStreamwisePeriodicRecoveredTemperature(unsigned long iPoint) const final {
    return streamwisePeriodicRecoveredTemperature(iPoint);
  }

  /*!
   * \brief Specify a vector to set the velocity components of the solution.
   * \param[in] iPoint - Point index.
   * \param[in] valVector - Pointer to the vector.
   */
  inline void SetVelSolutionVector(unsigned long iPoint, const su2double* valVector) final {
    for (unsigned long iDim = 0; iDim < nDim; iDim++) solution(iPoint, iDim + 1) = valVector[iDim];
  }

  /*!
   * \brief Get the density at time level n for dual-time stepping.
   * \param[in] iPoint - Point index.
   * \return Density at time level n.
   */
  inline su2double GetDensityTimeN(unsigned long iPoint) const final {
    return densityTimeN.size() > 0 ? densityTimeN(iPoint) : GetDensity(iPoint);
  }

  /*!
   * \brief Get the density at time level n-1 for dual-time stepping.
   * \param[in] iPoint - Point index.
   * \return Density at time level n-1.
   */
  inline su2double GetDensityTimeN1(unsigned long iPoint) const final {
    return densityTimeN1.size() > 0 ? densityTimeN1(iPoint) : GetDensity(iPoint);
  }

  /*!
   * \brief Set the density at time level n for dual-time stepping.
   * \param[in] iPoint - Point index.
   * \param[in] density - Density value.
   */
  inline void SetDensityTimeN(unsigned long iPoint, su2double density) { densityTimeN(iPoint) = density; }

  /*!
   * \brief Set the density at time level n-1 for dual-time stepping.
   * \param[in] iPoint - Point index.
   * \param[in] density - Density value.
   */
  inline void SetDensityTimeN1(unsigned long iPoint, su2double density) { densityTimeN1(iPoint) = density; }

  /*!
   * \brief Set the BC flag to true of the point.
   * \param[in] iPoint - Point index.
   */
  inline void SetStrongBC(unsigned long iPoint) { strongBC(iPoint) = true; }

  /*!
   * \brief Get the BC flag of the point
   * \param[in] iPoint - Point index.
   * \return The boolean flag of the strong boundary condition.
   */
  inline bool GetStrongBC(unsigned long iPoint) const final { return strongBC(iPoint); }

  /*!
   * \brief Set the BC flag to false of the point.
   * \param[in] iPoint - Point index.
   */
  inline void ResetStrongBC(unsigned long iPoint) { strongBC(iPoint) = false; }
};
