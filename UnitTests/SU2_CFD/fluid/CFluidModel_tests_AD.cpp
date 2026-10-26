/*!
 * \file CFluidModel_tests.cpp
 * \brief AD unit tests for the fluid model classes.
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
#include "../../../SU2_CFD/include/fluid/CPengRobinson.hpp"

void FluidModelADChecks(CFluidModel* fluidModel, su2double p, su2double t) {
  /*--- Consistency tests for the fluid model secondary variables and AD integration. ---*/

  /*--- Extract fluid density and static energy. ---*/
  fluidModel->SetTDStatePT(p, t);
  su2double valRho = fluidModel->GetDensity();
  su2double valE = fluidModel->GetStaticEnergy();

  /*--- Test 1: check consistency of pressure derivatives. ---*/
  AD::Reset();
  AD::StartRecording();
  AD::RegisterInput(valRho);
  AD::RegisterInput(valE);

  fluidModel->SetTDStateRhoe(valRho, valE);
  su2double valPPred = fluidModel->GetPressure();
  AD::RegisterOutput(valPPred);
  AD::StopRecording();

  SU2_TYPE::SetDerivative(valPPred, 1.0);
  AD::ComputeAdjoint();

  /*--- Extract pressure derivatives from fluid model and AD. ---*/
  const su2double dpdrhoEAD = SU2_TYPE::GetDerivative(valRho);
  const su2double dpdeRhoAD = SU2_TYPE::GetDerivative(valE);
  const su2double dpdrhoEPred = fluidModel->GetdPdrhoE();
  const su2double dpdeRhoPred = fluidModel->GetdPdeRho();

  CHECK(SU2_TYPE::GetValue(dpdrhoEAD) == Approx(SU2_TYPE::GetValue(dpdrhoEPred)));
  CHECK(SU2_TYPE::GetValue(dpdeRhoAD) == Approx(SU2_TYPE::GetValue(dpdeRhoPred)));

  /*--- Test 2: check consistency of temperature derivatives. ---*/
  AD::Reset();
  AD::StartRecording();
  AD::RegisterInput(valRho);
  AD::RegisterInput(valE);

  fluidModel->SetTDStateRhoe(valRho, valE);
  su2double valTPred = fluidModel->GetTemperature();

  AD::RegisterOutput(valTPred);
  AD::StopRecording();

  SU2_TYPE::SetDerivative(valTPred, 1.0);
  AD::ComputeAdjoint();

  /*--- Extract temperature derivatives from fluid model and AD. ---*/
  const su2double dTdrhoEAD = SU2_TYPE::GetDerivative(valRho);
  const su2double dTdeRhoAD = SU2_TYPE::GetDerivative(valE);
  const su2double dTdrhoEPred = fluidModel->GetdTdrhoE();
  const su2double dTdeRhoPred = fluidModel->GetdTdeRho();

  CHECK(SU2_TYPE::GetValue(dTdrhoEAD) == Approx(SU2_TYPE::GetValue(dTdrhoEPred)));
  CHECK(SU2_TYPE::GetValue(dTdeRhoAD) == Approx(SU2_TYPE::GetValue(dTdeRhoPred)));

  /*--- Test 3: check consistency of specific heat at constant pressure. ---*/
  const su2double drhodeP = -dpdeRhoAD / dpdrhoEAD;
  const su2double dTdeP = dTdeRhoAD + dTdrhoEAD * drhodeP;
  const su2double dhdeRho = 1 + dpdeRhoAD / valRho;
  const su2double dhdrhoE = -p * (1 / pow(valRho, 2)) + dpdrhoEAD / valRho;
  const su2double dhdeP = dhdeRho + drhodeP * dhdrhoE;
  const su2double cpAD = dhdeP / dTdeP;
  const su2double cpPred = fluidModel->GetCp();

  CHECK(SU2_TYPE::GetValue(cpAD) == Approx(SU2_TYPE::GetValue(cpPred)));

  /*--- Test 4: check consistency of secondary variables for non-reflecting boundary conditions.---*/
  AD::Reset();
  AD::StartRecording();
  AD::RegisterInput(p);
  AD::RegisterInput(valRho);

  fluidModel->ComputeDerivativeNRBCPrho(p, valRho);
  su2double valSPred = fluidModel->GetEntropy();

  AD::RegisterOutput(valSPred);
  AD::StopRecording();

  SU2_TYPE::SetDerivative(valSPred, 1.0);
  AD::ComputeAdjoint();
  const su2double dsdpRhoAD = SU2_TYPE::GetDerivative(p);
  const su2double dsdrhoPAD = SU2_TYPE::GetDerivative(valRho);
  const su2double dsdpRhoPred = fluidModel->GetdsdPRho();
  const su2double dsdrhoPPred = fluidModel->GetdsdrhoP();

  CHECK(SU2_TYPE::GetValue(dsdpRhoPred) == Approx(SU2_TYPE::GetValue(dsdpRhoAD)));
  CHECK(SU2_TYPE::GetValue(dsdrhoPPred) == Approx(SU2_TYPE::GetValue(dsdrhoPAD)));
}

TEST_CASE("AD test case for ideal gas fluid model", "[AD tests]") {
  CIdealGas* fluidModel = new CIdealGas(1.4, 287.0, true);
  FluidModelADChecks(fluidModel, 101325, 300.0);

  delete fluidModel;
}

TEST_CASE("AD test case for data-driven fluid model", "[AD tests]") {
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

  FluidModelADChecks(fluidModel, 3e5, 520.0);
  FluidModelADChecks(fluidModel, 1.83e6, 523.0);

  delete config;
  delete fluidModel;
}
