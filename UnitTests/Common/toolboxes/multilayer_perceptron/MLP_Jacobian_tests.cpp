/*!
 * \file MLP_Jacobian_tests.cpp
 * \brief Check if MLP is differentiable
 * \author E.C.Bunschoten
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
#include "../../../../Common/include/CConfig.hpp"
#if defined(HAVE_MLPCPP)
#define MLP_CUSTOM_TYPE su2double
#include "../../../../subprojects/MLPCpp/include/CLookUp_ANN.hpp"
#define USE_MLPCPP
#endif
#include <vector>

#ifdef USE_MLPCPP
TEST_CASE("MLP Jacobian test", "[LookUpANN]") {
  /* Create network with random weights */
  std::vector<size_t> nn = {3, 10, 10, 1};
  MLPToolbox::CNeuralNetwork mlp = MLPToolbox::CNeuralNetwork(nn);
  mlp.SetActivationFunction("gelu");
  mlp.RandomWeights();

  /* Enable Jacobian and Hessian computation */
  mlp.CalcJacobian(true);
  mlp.CalcHessian(true);

  /* Network input values */
  su2double valIn1, valIn2, valIn3;
  valIn1 = 0.2;
  valIn2 = 0.3;
  valIn3 = 0.9;

  /* Calculate Jacobians with AD */
  AD::Reset();
  AD::StartRecording();
  AD::RegisterInput(valIn1);
  AD::RegisterInput(valIn2);
  AD::RegisterInput(valIn3);

  mlp.SetInput(0, valIn1);
  mlp.SetInput(1, valIn2);
  mlp.SetInput(2, valIn3);
  mlp.Predict();

  su2double valOut = mlp.GetOutput(0);

  AD::RegisterOutput(valOut);
  AD::StopRecording();
  SU2_TYPE::SetDerivative(valOut, 1.0);
  AD::ComputeAdjoint();
  const su2double jacobianAD1 = SU2_TYPE::GetDerivative(valIn1);
  const su2double jacobianAD2 = SU2_TYPE::GetDerivative(valIn2);
  const su2double jacobianAD3 = SU2_TYPE::GetDerivative(valIn3);

  /* Retrieve analytical Jacobians */
  const su2double jacobianRef1 = mlp.GetJacobian(0, 0);
  const su2double jacobianRef2 = mlp.GetJacobian(0, 1);
  const su2double jacobianRef3 = mlp.GetJacobian(0, 2);

  /* Unit tests for Jacobians */
  CHECK(SU2_TYPE::GetValue(jacobianAD1) == Approx(SU2_TYPE::GetValue(jacobianRef1)));
  CHECK(SU2_TYPE::GetValue(jacobianAD2) == Approx(SU2_TYPE::GetValue(jacobianRef2)));
  CHECK(SU2_TYPE::GetValue(jacobianAD3) == Approx(SU2_TYPE::GetValue(jacobianRef3)));

  /* Calculate Hessians with AD */
  AD::Reset();
  AD::StartRecording();
  AD::RegisterInput(valIn1);
  AD::RegisterInput(valIn2);
  AD::RegisterInput(valIn3);

  mlp.SetInput(0, valIn1);
  mlp.SetInput(1, valIn2);
  mlp.SetInput(2, valIn3);
  mlp.Predict();

  su2double jacobianAnalytical = mlp.GetJacobian(0, 0);

  AD::RegisterOutput(jacobianAnalytical);
  AD::StopRecording();
  SU2_TYPE::SetDerivative(jacobianAnalytical, 1.0);
  AD::ComputeAdjoint();
  const su2double hessianAD1 = SU2_TYPE::GetDerivative(valIn1);
  const su2double hessianAD2 = SU2_TYPE::GetDerivative(valIn2);
  const su2double hessianAD3 = SU2_TYPE::GetDerivative(valIn3);

  /* Retrieve analytical Hessians */
  const su2double hessianRef1 = mlp.GetHessian(0, 0, 0);
  const su2double hessianRef2 = mlp.GetHessian(0, 0, 1);
  const su2double hessianRef3 = mlp.GetHessian(0, 0, 2);

  /* Unit tests on Hessians */
  CHECK(SU2_TYPE::GetValue(hessianAD1) == Approx(SU2_TYPE::GetValue(hessianRef1)));
  CHECK(SU2_TYPE::GetValue(hessianAD2) == Approx(SU2_TYPE::GetValue(hessianRef2)));
  CHECK(SU2_TYPE::GetValue(hessianAD3) == Approx(SU2_TYPE::GetValue(hessianRef3)));
}
#endif
