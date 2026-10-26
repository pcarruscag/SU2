/*!
 * \file CFluidModel_tests.cpp
 * \brief Unit tests for the fluid model classes.
 * \author E.Bunschoten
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
#include <sstream>
#include "../../../SU2_CFD/include/fluid/CFluidModel.hpp"
#include "../../../SU2_CFD/include/fluid/CIdealGas.hpp"
#include "../../../SU2_CFD/include/fluid/CDataDrivenFluid.hpp"

void FluidModelChecks(CFluidModel* fluidModel, const su2double p, const su2double t) {
  /*--- Check consistency of reverse look-up ---*/
  {
    fluidModel->SetTDStatePT(p, t);

    const su2double valRhoFluidmodel = fluidModel->GetDensity();
    const su2double valEFluidmodel = fluidModel->GetStaticEnergy();

    fluidModel->SetTDStateRhoe(valRhoFluidmodel, valEFluidmodel);
    CHECK(Approx(fluidModel->GetPressure()) == p);
    CHECK(Approx(fluidModel->GetTemperature()) == t);
  }
  /*--- Check internal consistency between primary and derived fluid properties ---*/
  fluidModel->SetTDStatePT(p, t);
  const su2double valRho = fluidModel->GetDensity();
  const su2double valE = fluidModel->GetStaticEnergy();

  const su2double dTdrhoE = fluidModel->GetdTdrhoE();
  const su2double dPdrhoE = fluidModel->GetdPdrhoE();
  const su2double dTdeRho = fluidModel->GetdTdeRho();
  const su2double dPdeRho = fluidModel->GetdPdeRho();

  su2double deltaRho = 1e-2, deltaE = 100.0;
  {
    fluidModel->SetTDStateRhoe(valRho + deltaRho, valE);
    const su2double tPlus = fluidModel->GetTemperature();
    const su2double pPlus = fluidModel->GetPressure();

    fluidModel->SetTDStateRhoe(valRho - deltaRho, valE);
    const su2double tMinus = fluidModel->GetTemperature();
    const su2double pMinus = fluidModel->GetPressure();
    const su2double dTdrhoEFD = (tPlus - tMinus) / (2 * deltaRho);
    const su2double dPdrhoEFD = (pPlus - pMinus) / (2 * deltaRho);

    CHECK(dTdrhoE == Approx(dTdrhoEFD));
    CHECK(dPdrhoE == Approx(dPdrhoEFD));
  }
  {
    fluidModel->SetTDStateRhoe(valRho, valE + deltaE);
    const su2double tPlus = fluidModel->GetTemperature();
    const su2double pPlus = fluidModel->GetPressure();

    fluidModel->SetTDStateRhoe(valRho, valE - deltaE);
    const su2double tMinus = fluidModel->GetTemperature();
    const su2double pMinus = fluidModel->GetPressure();
    const su2double dTdeRhoFD = (tPlus - tMinus) / (2 * deltaE);
    const su2double dPdeRhoFD = (pPlus - pMinus) / (2 * deltaE);

    CHECK(dTdeRho == Approx(dTdeRhoFD));
    CHECK(dPdeRho == Approx(dPdeRhoFD));
  }
}

TEST_CASE("Test case for ideal gas fluid model") {
  CIdealGas* fluidModel = new CIdealGas(1.4, 287.0);

  FluidModelChecks(fluidModel, 101325, 300.0);
  FluidModelChecks(fluidModel, 1e6, 600.0);

  delete fluidModel;
}

TEST_CASE("Test case for data-driven fluid model") {
  std::stringstream configOptions;

  configOptions << "SOLVER=RANS" << std::endl;
  configOptions << "KIND_TURB_MODEL=SA" << std::endl;
  configOptions << "SA_OPTIONS= NONE" << std::endl;
  configOptions << "REYNOLDS_NUMBER=1e6" << std::endl;
  configOptions << "FLUID_MODEL=DATADRIVEN_FLUID" << std::endl;
  configOptions << "USE_PINN=YES" << std::endl;
  configOptions << "INTERPOLATION_METHOD=MLP" << std::endl;
  configOptions << "FILENAMES_INTERPOLATOR=(src/SU2/UnitTests/SU2_CFD/fluid/MLP_PINN.mlp)" << std::endl;
  configOptions << "CONV_NUM_METHOD_FLOW=JST" << std::endl;

  /*--- Setup ---*/

  CConfig* config = new CConfig(configOptions, Su2Component::SU2_CFD, false);

  /*--- Define fluid model ---*/
  CDataDrivenFluid* fluidModel = new CDataDrivenFluid(config, false);

  /*--- Check fluid model consistency for several combinations of pressure-temperature. ---*/
  FluidModelChecks(fluidModel, 1.83e6, 523.0);
  FluidModelChecks(fluidModel, 2e5, 520.0);

  delete config;
  delete fluidModel;
}
