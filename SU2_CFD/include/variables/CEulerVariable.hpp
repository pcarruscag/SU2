/*!
 * \file CEulerVariable.hpp
 * \brief Class for defining the variables of the compressible Euler solver.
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
 * \brief Returns true if the upwind scheme of the flow equations is implemented for the fluid model (by a flux kernel,
 * see CNumericsSIMD).
 */
bool EulerUpwindImplemented(const CConfig* config);

/*!
 * \brief Returns the number of primitive variables for which to compute gradients.
 */
unsigned long EulerNPrimVarGrad(const CConfig* config, unsigned long ndim);

/*!
 * \class CEulerVariable
 * \brief Class for defining the variables of the compressible Euler solver.
 * \note Primitive variables (T, vx, vy, vz, P, rho, h, c)
 * \note Gradients and limiters (T, vx, vy, vz, P, rho)
 * \ingroup Euler_Equations
 * \author F. Palacios, T. Economon
 */
class CEulerVariable : public CFlowVariable {
 public:
  static constexpr size_t MAXNVAR = 12;

  template <class IndexType>
  struct CIndices {
    const IndexType nDim;
    CIndices(IndexType ndim, IndexType) : nDim(ndim) {}
    inline IndexType NDim() const { return nDim; }
    inline IndexType NSpecies() const { return 0; }
    inline IndexType Temperature() const { return 0; }
    inline IndexType Velocity() const { return 1; }
    inline IndexType Pressure() const { return nDim + 1; }
    inline IndexType Density() const { return nDim + 2; }
    inline IndexType Enthalpy() const { return nDim + 3; }
    inline IndexType SoundSpeed() const { return nDim + 4; }
    inline IndexType LaminarViscosity() const { return nDim + 5; }
    inline IndexType EddyViscosity() const { return nDim + 6; }
    inline IndexType ThermalConductivity() const { return nDim + 7; }
    inline IndexType CpTotal() const { return nDim + 8; }

    /*--- For compatible interface with NEMO. ---*/
    inline IndexType SpeciesDensities() const { return std::numeric_limits<IndexType>::max(); }
    inline IndexType TemperatureVe() const { return std::numeric_limits<IndexType>::max(); }
  };

 protected:
  const CIndices<unsigned long> indices;

  /*!< \brief Secondary variables (dPdrho_e, dPde_rho, dTdrho_e, dTde_rho, dmudrho_T, dmudT_rho, dktdrho_T, dktdT_rho)
   *          in compressible (Euler: 2, NS: 8) flows. */
  MatrixType secondary;

  MatrixType windGust; /*! < \brief Wind gust value */

  bool dataDrivenFluid = false; /*!< \brief Usage of data-driven fluid model. DatasetExtrapolation and FluidEntropy will
                                   not be sized if disabled. */
  su2vector<unsigned short> datasetExtrapolation; /*!< \brief Stores instances of dataset bounds violation when using
                                                     data-driven fluid models. */
  su2vector<unsigned long>
      nIterNewtonsolver;   /*!< \brief Stores number of Newton solver iterations when using data-driven fluid models. */
  VectorType fluidEntropy; /*!< \brief Stores the fluid entropy value as computed by the data-driven fluid model. */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] density - Value of the flow density (initialization value).
   * \param[in] velocity - Value of the flow velocity (initialization value).
   * \param[in] energy - Value of the flow energy (initialization value).
   * \param[in] npoint - Number of points/nodes/vertices in the domain.
   * \param[in] ndim - Number of dimensions of the problem.
   * \param[in] nvar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CEulerVariable(su2double density, const su2double* velocity, su2double energy, unsigned long npoint,
                 unsigned long ndim, unsigned long nvar, const CConfig* config);

  /*!
   * \brief Get the density at time level n for dual-time stepping.
   * \param[in] iPoint - Point index.
   * \return Density at time level n.
   */
  inline su2double GetDensityTimeN(unsigned long iPoint) const final { return GetSolutionTimeN(iPoint, 0); }

  /*!
   * \brief Get the density at time level n-1 for dual-time stepping.
   * \param[in] iPoint - Point index.
   * \return Density at time level n-1.
   */
  inline su2double GetDensityTimeN1(unsigned long iPoint) const final { return GetSolutionTimeN1(iPoint, 0); }

  /*!
   * \brief A virtual member.
   */
  inline void SetdPdrhoE(unsigned long iPoint, su2double dPdrhoE) { secondary(iPoint, 0) = dPdrhoE; }

  /*!
   * \brief A virtual member.
   */
  inline void SetdPdeRho(unsigned long iPoint, su2double dPdeRho) { secondary(iPoint, 1) = dPdeRho; }

  /*!
   * \brief Set the value of the pressure.
   */
  inline bool SetPressure(unsigned long iPoint, su2double pressure) final {
    primitive(iPoint, nDim + 1) = pressure;
    return pressure <= 0.0;
  }

  /*!
   * \brief Set the value of the speed of the sound.
   * \param[in] soundspeed2 - Value of soundspeed^2.
   */
  bool SetSoundSpeed(unsigned long iPoint, su2double soundspeed2) {
    if (soundspeed2 < 0.0) return true;
    primitive(iPoint, nDim + 4) = sqrt(soundspeed2);
    return false;
  }

  /*!
   * \brief Set the value of the enthalpy.
   */
  inline void SetEnthalpy(unsigned long iPoint) {
    primitive(iPoint, indices.Enthalpy()) =
        (solution(iPoint, nVar - 1) + primitive(iPoint, indices.Pressure())) / solution(iPoint, 0);
  }

  /*!
   * \brief Set all the primitive variables for compressible flows.
   */
  bool SetPrimVar(unsigned long iPoint, CFluidModel* fluidModel) final;

  /*!
   * \brief A virtual member.
   */
  void SetSecondaryVar(unsigned long iPoint, CFluidModel* fluidModel) override;

  /*!
   * \brief Get all the secondary variables.
   */
  inline const MatrixType& GetSecondary() const { return secondary; }

  /*!
   * \brief Get the secondary variables.
   * \param[in] iVar - Index of the variable.
   * \return Value of the secondary variable for the index <i>iVar</i>.
   */
  inline su2double GetSecondary(unsigned long iPoint, unsigned long iVar) const final {
    return secondary(iPoint, iVar);
  }

  /*!
   * \brief Set the value of the secondary variables.
   * \param[in] iVar - Index of the variable.
   * \param[in] iVar - Index of the variable.
   * \return Set the value of the secondary variable for the index <i>iVar</i>.
   */
  inline void SetSecondary(unsigned long iPoint, unsigned long iVar, su2double valSecondary) final {
    secondary(iPoint, iVar) = valSecondary;
  }

  /*!
   * \brief Set the value of the secondary variables.
   * \param[in] val_prim - Primitive variables.
   * \return Set the value of the secondary variable for the index <i>iVar</i>.
   */
  inline void SetSecondary(unsigned long iPoint, const su2double* valSecondary) final {
    for (unsigned long iVar = 0; iVar < nSecondaryVar; iVar++) secondary(iPoint, iVar) = valSecondary[iVar];
  }

  /*!
   * \brief Get the secondary variables of the problem.
   * \return Pointer to the secondary variable vector.
   */
  inline su2double* GetSecondary(unsigned long iPoint) final { return secondary[iPoint]; }

  /*!
   * \brief Set the value of the density for the incompressible flows.
   */
  inline bool SetDensity(unsigned long iPoint) final {
    primitive(iPoint, indices.Density()) = solution(iPoint, 0);
    return primitive(iPoint, indices.Density()) <= 0.0;
  }

  /*!
   * \brief Set the value of the temperature.
   * \param[in] temperature - how agitated the particles are :)
   */
  inline bool SetTemperature(unsigned long iPoint, su2double temperature) final {
    primitive(iPoint, indices.Temperature()) = temperature;
    return temperature <= 0.0;
  }

  /*!
   * \brief Get the flow pressure.
   * \return Value of the flow pressure.
   */
  inline su2double GetPressure(unsigned long iPoint) const final { return primitive(iPoint, indices.Pressure()); }

  /*!
   * \brief Get the speed of the sound.
   * \return Value of speed of the sound.
   */
  inline su2double GetSoundSpeed(unsigned long iPoint) const final { return primitive(iPoint, indices.SoundSpeed()); }

  /*!
   * \brief Get the enthalpy of the flow.
   * \return Value of the enthalpy of the flow.
   */
  inline su2double GetEnthalpy(unsigned long iPoint) const final { return primitive(iPoint, indices.Enthalpy()); }

  /*!
   * \brief Get the density of the flow.
   * \return Value of the density of the flow.
   */
  inline su2double GetDensity(unsigned long iPoint) const final { return solution(iPoint, 0); }

  /*!
   * \brief Get the energy of the flow.
   * \return Value of the energy of the flow.
   */
  inline su2double GetEnergy(unsigned long iPoint) const final {
    return solution(iPoint, nVar - 1) / solution(iPoint, 0);
  }

  /*!
   * \brief Get the temperature of the flow.
   * \return Value of the temperature of the flow.
   */
  inline su2double GetTemperature(unsigned long iPoint) const final { return primitive(iPoint, indices.Temperature()); }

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
   * \brief Set the velocity vector from the solution.
   * \param[in] val_velocity - Pointer to the velocity.
   */
  inline void SetVelocity(unsigned long iPoint) final {
    velocity2(iPoint) = 0.0;
    for (unsigned long iDim = 0; iDim < nDim; iDim++) {
      primitive(iPoint, iDim + indices.Velocity()) = solution(iPoint, iDim + 1) / solution(iPoint, 0);
      velocity2(iPoint) += pow(primitive(iPoint, iDim + indices.Velocity()), 2);
    }
  }

  /*!
   * \brief Set the velocity vector from the old solution.
   * \param[in] velocity - Pointer to the velocity.
   */
  inline void SetVelocityOld(unsigned long iPoint, const su2double* velocity) final {
    for (unsigned long iDim = 0; iDim < nDim; iDim++)
      solutionOld(iPoint, iDim + 1) = velocity[iDim] * solution(iPoint, 0);
  }

  /*!
   * \brief Set the momentum part of the truncation error to zero.
   * \param[in] iPoint - Point index.
   */
  inline void SetVelResTruncErrorZero(unsigned long iPoint) final {
    for (unsigned long iDim = 0; iDim < nDim; iDim++) resTruncError(iPoint, iDim + 1) = 0.0;
  }

  /*!
   * \brief Specify a vector to set the velocity components of the solution. Multiplied by density for compressible
   * cases. \param[in] iPoint - Point index. \param[in] valVector - Pointer to the vector.
   */
  inline void SetVelSolutionVector(unsigned long iPoint, const su2double* valVector) final {
    for (unsigned long iDim = 0; iDim < nDim; iDim++) solution(iPoint, iDim + 1) = GetDensity(iPoint) * valVector[iDim];
  }

  /*!
   * \brief Set fluid entropy
   * \param[in] iPoint - Node index
   * \param[in] entropy - fluid entropy value.
   */
  inline void SetEntropy(unsigned long iPoint, su2double entropy) { fluidEntropy[iPoint] = entropy; };

  /*!
   * \brief Get fluid entropy
   * \param[in] iPoint - Node index
   * \return Entropy - Fluid entropy value
   */
  inline su2double GetEntropy(unsigned long iPoint) const final { return fluidEntropy[iPoint]; }

  /*!
   * \brief Set dataset extrapolation instance
   * \param[in] iPoint - Node index
   * \param[in] extrapolation - Extrapolation instance (0 = within dataset, 1 = outside dataset)
   */
  inline void SetDataExtrapolation(unsigned long iPoint, unsigned short extrapolation) {
    datasetExtrapolation[iPoint] = extrapolation;
  };

  /*!
   * \brief Get dataset extrapolation instance
   * \param[in] iPoint - Node index
   * \return extrapolation - Extrapolation instance (0 = within dataset, 1 = outside dataset)
   */
  inline unsigned short GetDataExtrapolation(unsigned long iPoint) const final { return datasetExtrapolation[iPoint]; }

  /*!
   * \brief Set the number of iterations required by a Newton solver used by the fluid model.
   * \param[in] iPoint - Node index
   * \param[in] nIter - Number of iterations evaluated by the Newton solver
   */
  inline void SetNewtonSolverIterations(unsigned long iPoint, unsigned long nIter) final {
    nIterNewtonsolver[iPoint] = nIter;
  }

  /*!
   * \brief Get the number of iterations required by a Newton solver used by the fluid model.
   * \param[in] iPoint - Node index
   * \return Number of iterations evaluated by the Newton solver
   */
  inline unsigned long GetNewtonSolverIterations(unsigned long iPoint) const final { return nIterNewtonsolver[iPoint]; }

  /*!
   * \brief Maximum value that OutlierMitigation can have.
   */
  static constexpr auto MAX_OUTLIER_MITIGATION = std::numeric_limits<uint8_t>::max();

  /*!
   * \brief Marks outliers (0 ok, MAX_OUTLIER_MITIGATION maximum mitigation).
   */
  su2vector<uint8_t> outlierMitigation;
};
