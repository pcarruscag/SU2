/*!
 * \file CNEMOEulerVariable.hpp
 * \brief Class for defining the variables of the compressible NEMO Euler solver.
 * \author C. Garbacz, W. Maier, S.R. Copeland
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
#include "../fluid/CNEMOGas.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"

/*!
 * \class CNEMOEulerVariable
 * \brief Main class for defining the variables of the NEMO Euler's solver.
 * \note Primitive variables (rhos_s, T, Tve, vx, vy, vw, P, rho, h, a, rhoCvtr, rhoCvve)
 * \ingroup Euler_Equations
 * \author S. R. Copeland, F. Palacios, W. Maier, C. Garbacz
 */
class CNEMOEulerVariable : public CFlowVariable {
 public:
  static constexpr size_t MAXNVAR = 25;

  template <class IndexType>
  struct CIndices {
    const IndexType nDim, nSpecies;
    CIndices(IndexType ndim, IndexType nspecies) : nDim(ndim), nSpecies(nspecies) {}
    inline IndexType NDim() const {return nDim;}
    inline IndexType NSpecies() const {return nSpecies;}
    inline IndexType SpeciesDensities() const {return 0;}
    inline IndexType Temperature() const {return nSpecies;}
    inline IndexType TemperatureVe() const {return nSpecies+1;}
    inline IndexType Velocity() const {return nSpecies+2;}
    inline IndexType Pressure() const {return nSpecies+nDim+2;}
    inline IndexType Density() const {return nSpecies+nDim+3;}
    inline IndexType Enthalpy() const {return nSpecies+nDim+4;}
    inline IndexType SoundSpeed() const {return nSpecies+nDim+5;}
    inline IndexType RhoCvtr() const {return nSpecies+nDim+6;}
    inline IndexType RhoCvve() const {return nSpecies+nDim+7;}
    inline IndexType LaminarViscosity() const {return nSpecies+nDim+8;}
    inline IndexType EddyViscosity() const {return nSpecies+nDim+9;}

    inline IndexType CpTotal() const {return std::numeric_limits<IndexType>::max();}
    inline IndexType ThermalConductivity() const {return std::numeric_limits<IndexType>::max();}
  };

 protected:
  const CIndices<unsigned long> indices;

  bool ionization;          /*!< \brief Presence of charged species in gas mixture. */
  bool monoatomic = false;  /*!< \brief Presence of single species gas. */

  MatrixType precondBeta;  /*!< \brief Low Mach number preconditioner value, Beta. */

  /*--- Primitive variable definition ---*/
  MatrixType primitiveAux;            /*!< \brief Primitive auxiliary variables (Y_s, T, Tve, ...) in compressible flows. */

  /*--- Secondary variable definition ---*/
  MatrixType secondary;                /*!< \brief Primitive variables (T, vx, vy, vz, P, rho, h, c) in compressible flows. */
  CVectorOfMatrix gradientSecondary;  /*!< \brief Gradient of the primitive variables (T, vx, vy, vz, P, rho). */

  /*--- Other Necessary Variable Definition ---*/
  MatrixType dPdU;   /*!< \brief Partial derivative of pressure w.r.t. conserved variables. */
  MatrixType dTdU;   /*!< \brief Partial derivative of temperature w.r.t. conserved variables. */
  MatrixType dTvedU; /*!< \brief Partial derivative of vib.-el. temperature w.r.t. conserved variables. */
  MatrixType eves;   /*!< \brief energy of vib-el mode w.r.t. species. */
  MatrixType cvves;  /*!< \brief Specific heat of vib-el mode w.r.t. species. */
  VectorType gamma;  /*!< \brief Ratio of specific heats. */

  CNEMOGas *fluidmodel;

  /*!< \brief Index definition for NEMO pritimive variables. */
  unsigned long rhosIndex, tIndex, tveIndex, velIndex, pIndex,
  rhoIndex, hIndex, aIndex, rhocvtrIndex, rhocvveIndex,
  lamViscIndex, eddyViscIndex, nSpecies;

  su2double tveFreestream; /*!< \brief Freestream vib-el temperature. */
  const bool implicit;      /*!< \brief Implicit flag. */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] pressure - Value of the flow pressure (initialization value).
   * \param[in] massfrac - Value of the mass fraction (initialization value).
   * \param[in] mach - Value of the Mach number (initialization value).
   * \param[in] temperature - Value of the flow temperature (initialization value).
   * \param[in] temperatureVe - Value of the flow temperature_ve (initialization value).
   * \param[in] npoint - Number of points/nodes/vertices in the domain.
   * \param[in] val_nDim - Number of dimensions of the problem.
   * \param[in] val_nVar - Number of conserved variables.
   * \param[in] val_nVarPrim - Number of primitive variables.
   * \param[in] val_nVarPrimGrad - Number of primitive gradient variables.
   * \param[in] config - Definition of the particular problem.
   */
  CNEMOEulerVariable(su2double pressure, const su2double *massfrac,
                     const su2double *mach, su2double temperature,
                     su2double temperatureVe, unsigned long npoint,
                     unsigned long ndim,
                     unsigned long nvar, unsigned long nvalprim,
                     unsigned long nvarprimgrad, const CConfig *config, CNEMOGas *fluidmodel);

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

  /*---------------------------------------*/
  /*---          U,V,S Routines         ---*/
  /*---------------------------------------*/

  /*!
   * \brief Set the value of the primitive variables.
   * \param[in] iVar - Index of the variable.
   * \param[in] iVar - Index of the variable.
   * \return Set the value of the primitive variable for the index <i>iVar</i>.
   */
  inline void SetSecondary(unsigned long iPoint, unsigned long iVar, su2double valSecondary) final {secondary(iPoint,iVar) = valSecondary; }

  /*!
   * \brief Set the value of the primitive variables.
   * \param[in] val_prim - Primitive variables.
   * \return Set the value of the primitive variable for the index <i>iVar</i>.
   */
  inline void SetSecondary(unsigned long iPoint, const su2double *valSecondary) final {
    for (unsigned long iVar = 0; iVar < nSecondaryVar; iVar++)
      secondary(iPoint,iVar) = valSecondary[iVar];
  }

  /*!
   * \brief Set the value of the primitive auxiliary variables - with mass fractions.
   * \param[in] iVar - Index of the variable.
   * \param[in] iVar - Index of the variable.
   * \return Set the value of the primitive variable for the index <i>iVar</i>.
   */
  inline void SetPrimitiveAux(unsigned long iPoint, unsigned long iVar, su2double prim) { primitiveAux(iPoint,iVar) = prim; }

  /*!
   * \brief Get the primitive variables for all points.
   * \return Reference to primitives.
   */
  inline const MatrixType& GetPrimitiveAux() const { return primitiveAux; }

  /*!
   * \brief Get the primitive variables.
   * \param[in] iVar - Index of the variable.
   * \return Value of the primitive variable for the index <i>iVar</i>.
   */
  inline su2double GetSecondary(unsigned long iPoint, unsigned long iVar) const final {return secondary(iPoint,iVar); }

  /*!
   * \brief Get the primitive variables of the problem.
   * \return Pointer to the primitive variable vector.
   */
  inline su2double *GetSecondary(unsigned long iPoint) final { return secondary[iPoint]; }

  /*!
   * \brief Set all the primitive variables for compressible flows.
   */
  bool SetPrimVar(unsigned long iPoint, CFluidModel *fluidModel) override;

   /*!
  * \brief Set all the primitive and secondary variables from the conserved vector.
  */
  bool Cons2PrimVar(su2double *u, su2double *v, su2double *dPdU,
                    su2double *dTdU, su2double *dTvedU, su2double *valEves,
                    su2double *valCvves);

  /*---------------------------------------*/
  /*---   Specific variable routines    ---*/
  /*---------------------------------------*/

   /*!
   * \brief Set the norm 2 of the velocity.
   * \return Norm 2 of the velocity vector.
   */
  void SetVelocity2(unsigned long iPoint) final;

  /*!
   * \brief Get the flow pressure.
   * \return Value of the flow pressure.
   */
  inline su2double GetPressure(unsigned long iPoint) const final { return primitive(iPoint,pIndex); }

  /*!
   * \brief Get the speed of the sound.
   * \return Value of speed of the sound.
   */
  inline su2double GetSoundSpeed(unsigned long iPoint) const final { return primitive(iPoint,aIndex); }

  /*!
   * \brief Get the enthalpy of the flow.
   * \return Value of the enthalpy of the flow.
   */
  inline su2double GetEnthalpy(unsigned long iPoint) const final { return primitive(iPoint,hIndex); }

  /*!
   * \brief Get the density of the flow.
   * \return Value of the density of the flow.
   */
  inline su2double GetDensity(unsigned long iPoint) const final { return primitive(iPoint,rhoIndex); }

  /*!
   * \brief Get the specie density of the flow.
   * \return Value of the specie density of the flow.
   */
  inline su2double GetDensity(unsigned long iPoint, unsigned long species) const final { return primitive(iPoint,rhosIndex+species); }

  /*!
   * \brief Get the energy of the flow.
   * \return Value of the energy of the flow.
   */
  inline su2double GetEnergy(unsigned long iPoint) const final { return solution(iPoint,nSpecies+nDim)/primitive(iPoint,rhoIndex); }

  /*!
   * \brief Get the temperature of the flow.
   * \return Value of the temperature of the flow.
   */
  inline su2double GetTemperature(unsigned long iPoint) const final { return primitive(iPoint,tIndex); }

  /*!
   * \brief Get the velocity of the flow.
   * \param[in] iDim - Index of the dimension.
   * \return Value of the velocity for the dimension <i>iDim</i>.
   */
  inline su2double GetVelocity(unsigned long iPoint, unsigned long iDim) const final { return primitive(iPoint,velIndex+iDim); }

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
  inline su2double GetProjVel(unsigned long iPoint, const su2double *valVector) const final {
    su2double projVel = 0.0;
    for (unsigned long iDim = 0; iDim < nDim; iDim++)
      projVel += primitive(iPoint,velIndex+iDim)*valVector[iDim];
    return projVel;
  }

  /*!
   * \brief Set the velocity vector from the solution.
   * \param[in] val_velocity - Pointer to the velocity.
   */
  inline void SetVelocity(unsigned long iPoint) final {
    velocity2(iPoint) = 0.0;
    for (unsigned long iDim = 0; iDim < nDim; iDim++) {
      primitive(iPoint,velIndex+iDim) = solution(iPoint,nSpecies+iDim) / primitive(iPoint,rhoIndex);
      velocity2(iPoint) += pow(primitive(iPoint,velIndex+iDim),2);
    }
  }

  /*!
   * \brief Set the velocity vector from the old solution.
   * \param[in] velocity - Pointer to the velocity.
   */
  inline void SetVelocityOld(unsigned long iPoint, const su2double *velocity) final {
    for (unsigned long iDim = 0; iDim < nDim; iDim++){
      solutionOld(iPoint,nSpecies+iDim) = velocity[iDim]*primitive(iPoint,rhoIndex);
     }
  }

  /*!
   * \brief A virtual member.
   * \return Value of the vibrational-electronic temperature.
   */
  inline su2double GetTemperatureVe(unsigned long iPoint) const final
                                    { return primitive(iPoint,tveIndex); }

  /*!
   * \brief Sets the vibrational electronic temperature of the flow.
   * \return Value of the temperature of the flow.
   */
  inline bool SetTemperatureVe(unsigned long iPoint, su2double tve) final
                               { primitive(iPoint,tveIndex) = tve; return false; }

  /*!
   * \brief Get the mixture specific heat at constant volume (trans.-rot.).
   * \return \f$\rho C^{t-r}_{v} \f$
   */
  inline su2double GetRhoCvTr(unsigned long iPoint) const final
                              { return primitive(iPoint,rhocvtrIndex); }

  /*!
   * \brief Get the mixture specific heat at constant volume (vib.-el.).
   * \return \f$\rho C^{v-e}_{v} \f$
   */
  inline su2double GetRhoCvVe(unsigned long iPoint) const final
                              { return primitive(iPoint,rhocvveIndex); }

  /*!
   * \brief Returns the stored value of Eve at the specified node
   */
  inline su2double *GetEve(unsigned long iPoint) { return eves[iPoint]; }

  /*!
   * \brief Returns the value of Cvve at the specified node
   */
  su2double *GetCvve(unsigned long iPoint) { return cvves[iPoint]; }

  /*!
   * \brief Set partial derivative of pressure w.r.t. density \f$\frac{\partial P}{\partial \rho_s}\f$
   */
  inline su2double *GetdPdU(unsigned long iPoint) final { return dPdU[iPoint]; }

  /*!
   * \brief Set partial derivative of temperature w.r.t. density \f$\frac{\partial T}{\partial \rho_s}\f$
   */
  inline su2double *GetdTdU(unsigned long iPoint) final { return dTdU[iPoint]; }

  /*!
   * \brief Set partial derivative of vib.-el. temperature w.r.t. density \f$\frac{\partial T^{V-E}}{\partial \rho_s}\f$
   */
  inline su2double *GetdTvedU(unsigned long iPoint) final { return dTvedU[iPoint]; }

  /*!
   * \brief Get the mass fraction \f$\rho_s / \rho \f$ of species s.
   * \param[in] species - Index of species s.
   * \return Value of the mass fraction of species s.
   */
  inline su2double GetMassFraction(unsigned long iPoint, unsigned long species) const final {
    return primitive(iPoint,rhosIndex+species) / primitive(iPoint,rhoIndex);
  }

  /*!
   * \brief Returns the stored value of Gamma at the specified node
   */
  inline su2double GetGamma(unsigned long iPoint) { return gamma(iPoint); }

  /*---------------------------------------*/
  /*---           NEMO indices          ---*/
  /*---------------------------------------*/

  /*!
   * \brief Retrieves the value of the species density in the primitive variable vector.
   */
  inline unsigned short GetRhosIndex() const { return rhosIndex; }

  /*!
   * \brief Retrieves the value of the total density in the primitive variable vector.
   */
  inline unsigned short GetRhoIndex() const { return rhoIndex; }

  /*!
   * \brief Retrieves the value of the pressure in the primitive variable vector.
   */
  inline unsigned short GetPIndex() const { return pIndex; }

  /*!
   * \brief Retrieves the value of the in temperature the primitive variable vector.
   */
  inline unsigned short GetTIndex() const { return tIndex; }

  /*!
   * \brief Retrieves the value of the vibe-elec temperature in the primitive variable vector.
   */
  inline unsigned short GetTveIndex() const { return tveIndex; }

  /*!
   * \brief Retrieves the value of the velocity  in the primitive variable vector.
   */
  inline unsigned short GetVelIndex() const { return velIndex; }

  /*!
   * \brief Retrieves the value of the enthalpy in the primitive variable vector.
   */
  inline unsigned short GetHIndex() const { return hIndex; }

  /*!
   * \brief Retrieves the value of the soundspeed in the primitive variable vector.
   */
  inline unsigned short GetAIndex() const { return aIndex; }

  /*!
   * \brief Retrieves the value of the RhoCvtr in the primitive variable vector.
   */
  inline unsigned short GetRhoCvtrIndex() const { return rhocvtrIndex; }

  /*!
   * \brief Retrieves the value of the RhoCvve in the primitive variable vector.
   */
  inline unsigned short GetRhoCvveIndex() const { return rhocvveIndex; }

  /*!
   * \brief Specify a vector to set the velocity components of the solution. Multiplied by density for compressible cases.
   * \param[in] iPoint - Point index.
   * \param[in] valVector - Pointer to the vector.
   */
  inline void SetVelSolutionVector(unsigned long iPoint, const su2double *valVector) final {
    for (unsigned long iDim = 0; iDim < nDim; iDim++)
      solution(iPoint, nSpecies+iDim) = primitive(iPoint,rhoIndex) * valVector[iDim];
  }

  /*!
   * \brief Set the momentum part of the truncation error to zero.
   * \param[in] iPoint - Point index.
   */
  inline void SetVelResTruncErrorZero(unsigned long iPoint) final {
    for (unsigned long iDim = 0; iDim < nDim; iDim++) resTruncError(iPoint,nSpecies+iDim) = 0.0;
  }

};
