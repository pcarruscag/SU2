/*!
 * \file CElementProperty.hpp
 * \brief Light classes to define finite element properties.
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

/*!
 * \class CProperty
 * \ingroup Elasticity_Equations
 * \brief Base class for defining element properties.
 * \author R. Sanchez
 * \version 8.5.0 "Harrier"
 */
class CProperty {
 protected:
  unsigned long iMatProp = 0; /*!< \brief Index of the properties (E, Nu) for the structural model used. */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] matProp - Index of the physical properties (E,nu,rho,rho_dead_load) assigned to the element.
   */
  CProperty(unsigned long matProp) : iMatProp(matProp) {}

  /*!
   * \brief Destructor of the class.
   */
  virtual ~CProperty(void) {}

  /*!
   * \brief Get the material model to use for the element.
   */
  inline virtual unsigned long GetMatMod(void) const { return 0; }

  /*!
   * \brief Get index of the physical properties.
   */
  inline unsigned long GetMatProp(void) const { return iMatProp; }

  /*!
   * \brief Get index of the electric properties.
   */
  inline virtual unsigned long GetElectricProp(void) const { return 0; }

  /*!
   * \brief Get index of the design variable.
   */
  inline virtual unsigned long GetDV(void) const { return 0; }

  /*!
   * \brief Set the Design density (topology optimization variable).
   */
  inline virtual void SetDesignDensity(su2double density) {}

  /*!
   * \brief Get the value of the Design density.
   */
  inline virtual su2double GetDesignDensity(void) const { return 0.0; }

  /*!
   * \brief Set the Physical density (used to penalize element stiffness by the FEM solver).
   */
  inline virtual void SetPhysicalDensity(su2double density) {}

  /*!
   * \brief Get the value of the Physical density.
   */
  inline virtual su2double GetPhysicalDensity(void) const { return 0.0; }

  /*!
   * \brief Extract the derivative of the Design density.
   */
  inline virtual su2double GetAdjointDensity(void) { return 0.0; }

  /*!
   * \brief Register the Design density as an AD input variable.
   */
  inline virtual void RegisterDensity(void) {}
};

/*!
 * \class CElementProperty
 * \ingroup Elasticity_Equations
 * \brief Class for defining element properties for the structural solver.
 * \author R. Sanchez
 * \version 8.5.0 "Harrier"
 */
class CElementProperty final : public CProperty {
 private:
  unsigned long iMatMod = 0;       /*!< \brief Index of the material model used. */
  unsigned long iElectricProp = 0; /*!< \brief Index of the electric properties (Em) for the structural model used. */
  unsigned long iDV = 0;           /*!< \brief Index of the group of design variables to which the element belongs. */
  su2double designRho = 1.0;       /*!< \brief Value of the design density for material-based topology optimization. */
  su2double physicalRho = 1.0; /*!< \brief Value of the physical density for material-based topology optimization. */

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] matModel - Type of material model (i.e. numerics) for the element, see FEA_TERM etc. in
   * option_structure.hpp. \param[in] matProp - Index of the physical properties (E,nu,rho,rho_dead_load) assigned
   * to the element. \param[in] electricProp - Index of the electric properties. \param[in] dv - Index of the
   * design variable assigned to the element (bound to a material property by "DESIGN_VARIABLE_FEA"). \param[in]
   * valDensity - Value for Design and Physical densities (topology optimization variables).
   */
  CElementProperty(unsigned long matModel, unsigned long matProp, unsigned long electricProp, unsigned long dv,
                   su2double density = 1.0)
      : CProperty(matProp),
        iMatMod(matModel),
        iElectricProp(electricProp),
        iDV(dv),
        designRho(density),
        physicalRho(density) {}

  /*!
   * \brief Destructor of the class.
   */
  ~CElementProperty(void) override {}

  /*!
   * \brief Get the material model to use for the element.
   */
  inline unsigned long GetMatMod(void) const override { return iMatMod; }

  /*!
   * \brief Get index of the electric properties.
   */
  inline unsigned long GetElectricProp(void) const override { return iElectricProp; }

  /*!
   * \brief Get index of the design variable.
   */
  inline unsigned long GetDV(void) const override { return iDV; }

  /*!
   * \brief Set the Design density (topology optimization variable).
   */
  inline void SetDesignDensity(su2double density) override { designRho = density; }

  /*!
   * \brief Get the value of the Design density.
   */
  inline su2double GetDesignDensity(void) const override { return designRho; }

  /*!
   * \brief Set the Physical density (used to penalize element stiffness by the FEM solver).
   */
  inline void SetPhysicalDensity(su2double density) override { physicalRho = density; }

  /*!
   * \brief Get the value of the Physical density.
   */
  inline su2double GetPhysicalDensity(void) const override { return physicalRho; }

  /*!
   * \brief Extract the derivative of the Design density.
   */
  inline su2double GetAdjointDensity(void) override {
    su2double der = SU2_TYPE::GetDerivative(designRho);
    AD::ResetInput(designRho);
    return der;
  }

  /*!
   * \brief Register the Design density as an AD input variable.
   */
  inline void RegisterDensity(void) override { AD::RegisterInput(designRho); }
};
