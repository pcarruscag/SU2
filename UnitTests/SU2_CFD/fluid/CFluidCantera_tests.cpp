/*!
 * \file CFluidCantera_tests.cpp
 * \brief Unit tests for Cantera fluid model.
 * \author C.Morales Ubal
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

#include "catch.hpp"

#include <cmath>

#ifdef HAVE_CANTERA
#include "../../../SU2_CFD/include/fluid/CFluidCantera.hpp"
#include <cantera/core.h>

using namespace Cantera;

TEST_CASE("Fluid_Cantera", "[Multicomponent_flow]") {
  /*--- Cantera fluid model unit test cases. ---*/

  Su2Component software = Su2Component::SU2_CFD;
  CConfig config("src/SU2/UnitTests/SU2_CFD/fluid/multicomponent_cantera.cfg", software, true);

  /*--- Create Cantera fluid model. ---*/
  CFluidCantera fluid(config.GetPressureThermodynamic(), &config);

  /*--- Set state using the scalars of the config file and the temperature. ---*/
  const su2double* scalar = config.GetSpeciesInit();
  const su2double temperature = 300.0;
  fluid.SetTDStateT(temperature, scalar);

  /*--- Check values for density and heat capacity. ---*/

  su2double density = fluid.GetDensity();
  su2double cp = fluid.GetCp();
  CHECK(density == Approx(0.924236));
  CHECK(cp == Approx(1277.91));
}
TEST_CASE("Fluid_Cantera_Combustion", "[Reacting_flow]") {
  /*--- Cantera fluid model unit test cases. ---*/

  Su2Component software = Su2Component::SU2_CFD;
  CConfig config("src/SU2/UnitTests/SU2_CFD/fluid/multicomponent_cantera.cfg", software, true);

  /*--- Create Cantera fluid model. ---*/
  CFluidCantera fluid(config.GetPressureThermodynamic(), &config);

  /*--- Set state using the scalars of the config file and the temperature. ---*/
  const su2double* scalar = config.GetSpeciesInit();
  const su2double temperature = 1900.0;
  fluid.SetTDStateT(temperature, scalar);

  /*--- Compute chemical source terms. ---*/
  fluid.ComputeChemicalSourceTerm();

  /*--- Check values for source terms. ---*/

  su2double sourceTermH2 = fluid.GetChemicalSourceTerm(0);
  su2double sourceTermO2 = fluid.GetChemicalSourceTerm(1);
  CHECK(sourceTermH2 == Approx(-0.13633797171426));
  CHECK(sourceTermO2 == Approx(-2.16321066087493));
}
TEST_CASE("Fluid_Cantera_LargeMechanism", "[Multicomponent_flow]") {
  /*--- Three transported species in a mechanism with more species than the transported set. ---*/

  Su2Component software = Su2Component::SU2_CFD;
  CConfig config("src/SU2/UnitTests/SU2_CFD/fluid/multicomponent_cantera_gri30.cfg", software, true);
  CFluidCantera fluid(config.GetPressureThermodynamic(), &config);

  const su2double* scalar = config.GetSpeciesInit();
  fluid.SetTDStateT(300.0, scalar);
  const su2double density = fluid.GetDensity();
  CHECK(density > 1.0);
  CHECK(density < 1.4);
  CHECK(fluid.GetMassDiffusivity(0) > 0.0);
  CHECK(fluid.GetLaminarViscosity() > 0.0);

  /*--- Temperature recovered from the enthalpy of a given state. ---*/

  fluid.SetTDStateT(1500.0, scalar);
  const su2double enthalpy = fluid.GetEnthalpy();
  fluid.SetTDStateH(enthalpy, scalar);
  CHECK(fluid.GetTemperatureIterationFailed() == false);
  CHECK(fluid.GetTemperature() == Approx(1500.0).margin(1e-4));

  /*--- The result does not depend on the temperature guess, which is used only once. ---*/

  fluid.SetTemperatureGuess(1490.0);
  fluid.SetTDStateH(enthalpy, scalar);
  CHECK(fluid.GetTemperature() == Approx(1500.0).margin(1e-4));
  fluid.SetTemperatureGuess(5.0);
  fluid.SetTDStateH(enthalpy, scalar);
  CHECK(fluid.GetTemperatureIterationFailed() == false);
  CHECK(fluid.GetTemperature() == Approx(1500.0).margin(1e-4));

  /*--- An enthalpy outside the range of the thermodynamic data is flagged. ---*/

  fluid.SetTDStateH(1e12, scalar);
  CHECK(fluid.GetTemperatureIterationFailed() == true);
}
TEST_CASE("Fluid_Cantera_SourceJacobian", "[Reacting_flow]") {
  /*--- Diagonal chemical source Jacobian of the one-step methane mechanism. ---*/

  Su2Component software = Su2Component::SU2_CFD;
  CConfig config("src/SU2/UnitTests/SU2_CFD/fluid/one_step_ch4.cfg", software, true);
  CFluidCantera fluid(config.GetPressureThermodynamic(), &config);

  const su2double temperature = 1800.0;
  su2double scalar[4] = {0.2226, 0.05, 0.0446, 0.05};
  fluid.SetTDStateT(temperature, scalar);
  fluid.ComputeChemicalSourceTerm();

  const su2double sourceO2 = fluid.GetChemicalSourceTerm(0);
  const su2double sourceCH4 = fluid.GetChemicalSourceTerm(2);
  CHECK(sourceCH4 < 0.0);

  /*--- Reactants are consumed, so their Jacobian is negative; products have no sink. ---*/

  CHECK(fluid.GetChemicalSourceJacobian(0) < 0.0);
  CHECK(fluid.GetChemicalSourceJacobian(1) == 0.0);
  CHECK(fluid.GetChemicalSourceJacobian(2) < 0.0);
  CHECK(fluid.GetChemicalSourceJacobian(3) == 0.0);

  /*--- The rate is first order in CH4. The finite difference also contains the density change from moving N2
   *    into CH4, which the Jacobian (at fixed density) does not, hence the tolerance. ---*/

  const su2double delta = 1e-6;
  scalar[2] += delta;
  fluid.SetTDStateT(temperature, scalar);
  fluid.ComputeChemicalSourceTerm();
  const su2double slopeCH4 = (fluid.GetChemicalSourceTerm(2) - sourceCH4) / delta;
  CHECK(fluid.GetChemicalSourceJacobian(2) * fluid.GetDensity() == Approx(slopeCH4).epsilon(0.1));
  CHECK(sourceO2 < 0.0);

  /*--- Below CANTERA_DC_MIN_TEMP (500 K by default) the chemistry is skipped. ---*/

  scalar[2] -= delta;
  fluid.SetTDStateT(400.0, scalar);
  fluid.ComputeChemicalSourceTerm();
  for (int iVar = 0; iVar < 4; iVar++) {
    CHECK(fluid.GetChemicalSourceTerm(iVar) == 0.0);
    CHECK(fluid.GetChemicalSourceJacobian(iVar) == 0.0);
  }
  CHECK(fluid.GetHeatRelease() == 0.0);

  fluid.SetTDStateT(600.0, scalar);
  fluid.ComputeChemicalSourceTerm();
  CHECK(fluid.GetChemicalSourceTerm(2) != 0.0);
}
#endif
