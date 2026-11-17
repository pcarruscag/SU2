/*!
 * \file CNumericsSIMD_tests.cpp
 * \brief Unit tests of the edge flux kernels of the compressible flow solver.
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

/*--- The kernels are included first, so that they cannot use the SIMD types of the interface by accident. ---*/
#include "../../../SU2_CFD/include/numerics_simd/flow/convection/upwind.hpp"
#include "../../../SU2_CFD/include/numerics_simd/flow/convection/centered.hpp"
#include "../../../SU2_CFD/include/numerics_simd/flow/diffusion/viscous_fluxes.hpp"
#include "../../../SU2_CFD/include/numerics_simd/CNumericsSIMDKernel.hpp"
#include "../../../SU2_CFD/include/numerics/flow/convection/upwind_factory.hpp"
#include "../../../SU2_CFD/include/numerics/flow/flow_diffusion.hpp"

#include "catch.hpp"
#include "../../UnitQuadTestCase.hpp"

namespace {

/*!
 * \brief Smooth, non-uniform flow, so that the gradients, limiters, and sensors are not trivial.
 */
void SetNonUniformFlow(const CConfig& config, const CGeometry& geometry, CSolver& solver) {
  auto* nodes = solver.GetNodes();
  const auto nDim = geometry.GetnDim();
  const su2double gamma = config.GetGamma();
  const su2double rhoInf = config.GetDensityFreeStreamND();
  const su2double pInf = config.GetPressureFreeStreamND();
  const su2double* velInf = config.GetVelocityFreeStreamND();
  const su2double speedInf = GeometryToolbox::Norm(nDim, velInf);

  for (auto iPoint = 0ul; iPoint < geometry.GetnPoint(); ++iPoint) {
    const auto* x = geometry.nodes->GetCoord(iPoint);
    const su2double rho = rhoInf * (1 + 0.1 * sin(3 * x[0] + 2 * x[1]) * cos(2 * x[2] + 1));
    const su2double p = pInf * (1 + 0.1 * cos(2 * x[0] - x[1]) * sin(3 * x[2] + 0.5));
    su2double vel[3], vel2 = 0;
    for (auto iDim = 0u; iDim < nDim; ++iDim) {
      vel[iDim] = velInf[iDim] + 0.2 * speedInf * sin(2 * x[(iDim + 1) % 3] + x[iDim] + iDim);
      vel2 += vel[iDim] * vel[iDim];
    }
    nodes->SetSolution(iPoint, 0, rho);
    for (auto iDim = 0u; iDim < nDim; ++iDim) nodes->SetSolution(iPoint, iDim + 1, rho * vel[iDim]);
    nodes->SetSolution(iPoint, nDim + 1, p / (gamma - 1) + 0.5 * rho * vel2);
  }
}

/*!
 * \brief Assembles the fluxes of all edges, in groups of the SIMD size as the solver does.
 */
std::vector<passivedouble> Assemble(const CNumericsSIMD& numerics, const CConfig& config, const CGeometry& geometry,
                                    const CVariable& nodes, CSysVector<su2double>& vector,
                                    CSysMatrix<su2mixedfloat>& matrix) {
  vector.SetValZero();
  matrix.SetValZero();

  const auto nEdge = geometry.GetnEdge();
  for (auto k = 0ul; k < nEdge; k += Double::SIZE) {
    Int iEdge;
    Double mask;
    for (auto j = 0ul; j < Double::SIZE; ++j) {
      const bool in = (k + j < nEdge);
      mask[j] = in;
      iEdge[j] = k + j * in;
    }
    numerics.ComputeFlux(iEdge, config, geometry, nodes, UpdateType::COLORING, mask, vector, matrix, nullptr);
  }

  /*--- Flatten the residual and the diagonal and off-diagonal blocks. ---*/
  std::vector<passivedouble> values;
  const auto nVar = vector.GetNVar();
  for (auto iPoint = 0ul; iPoint < geometry.GetnPoint(); ++iPoint) {
    for (auto iVar = 0ul; iVar < nVar; ++iVar) values.push_back(SU2_TYPE::GetValue(vector(iPoint, iVar)));
  }
  auto addBlock = [&](unsigned long iPoint, unsigned long jPoint) {
    auto block = matrix.GetBlockView(iPoint, jPoint);
    for (auto iVar = 0ul; iVar < nVar; ++iVar)
      for (auto jVar = 0ul; jVar < nVar; ++jVar) values.push_back(SU2_TYPE::GetValue(block(iVar, jVar)));
  };
  for (auto iPoint = 0ul; iPoint < geometry.GetnPoint(); ++iPoint) addBlock(iPoint, iPoint);
  for (auto iEdge = 0ul; iEdge < nEdge; ++iEdge) {
    const auto iPoint = geometry.edges->GetNode(iEdge, 0);
    const auto jPoint = geometry.edges->GetNode(iEdge, 1);
    addBlock(iPoint, jPoint);
    addBlock(jPoint, iPoint);
  }
  return values;
}

/*!
 * \brief Compares the SIMD and the scalar (one edge at a time) versions of a kernel.
 */
template <template <class> class Scheme>
void CompareKernels(const std::string& options) {
  UnitQuadTestCase testCase;
  testCase.AddOption(options);
  testCase.AddOption("TIME_DISCRE_FLOW= EULER_IMPLICIT");
  testCase.InitConfig();
  testCase.InitGeometry();
  testCase.InitSolver();

  auto& config = *testCase.config;
  auto& geometry = *testCase.geometry;
  auto* solver = testCase.solver[FLOW_SOL];
  REQUIRE(geometry.GetnDim() == 3);

  cout.rdbuf(nullptr);
  SetNonUniformFlow(config, geometry, *solver);
  solver->Preprocessing(&geometry, testCase.solver, &config, MESH_0, 0, RUNTIME_FLOW_SYS, false);
  solver->SetTimeStep(&geometry, testCase.solver, &config, MESH_0, 0);
  cout.rdbuf(testCase.origBuf);

  int iMesh = MESH_0;
  const CVariable* turbVars = nullptr;
  const CNumericsSIMDKernel<Scheme<CCompressibleViscousFlux<3, Double> > > simd(config, iMesh, turbVars);
  const CNumericsSIMDKernel<Scheme<CCompressibleViscousFlux<3, su2double> > > scalar(config, iMesh, turbVars);

  const auto& nodes = *solver->GetNodes();
  const auto valuesSIMD = Assemble(simd, config, geometry, nodes, solver->linSysRes, solver->jacobian);
  const auto valuesScalar = Assemble(scalar, config, geometry, nodes, solver->linSysRes, solver->jacobian);
  REQUIRE(valuesSIMD.size() == valuesScalar.size());

  passivedouble maxAbs = 0;
  for (auto x : valuesSIMD) {
    REQUIRE(std::isfinite(x));
    maxAbs = std::max(maxAbs, std::abs(x));
  }
  REQUIRE(maxAbs > 0);

  /*--- The same operations in a different order (e.g. fused multiply-add) may change the last digits. ---*/
  const passivedouble tol = 1e-13 * maxAbs;
  size_t nDiff = 0;
  for (size_t i = 0; i < valuesSIMD.size(); ++i) nDiff += std::abs(valuesSIMD[i] - valuesScalar[i]) > tol;
  CHECK(nDiff == 0);
}

/*!
 * \brief Compares the boundary kernels with the CNumerics they replace (see CEulerSolver::BoundaryFluxResidual),
 * on all the vertices of the first marker, with ghost states that differ from the interior.
 */
template <template <class> class Scheme>
void CompareBoundaryKernels(const std::string& options, UPWIND upwind, bool viscous) {
  UnitQuadTestCase testCase;
  testCase.AddOption(options);
  testCase.AddOption("TIME_DISCRE_FLOW= EULER_IMPLICIT");
  testCase.InitConfig();
  testCase.InitGeometry();
  testCase.InitSolver();

  auto& config = *testCase.config;
  auto& geometry = *testCase.geometry;
  auto* solver = testCase.solver[FLOW_SOL];
  constexpr unsigned short nDim = 3, nVar = nDim + 2;
  REQUIRE(geometry.GetnDim() == nDim);

  cout.rdbuf(nullptr);
  SetNonUniformFlow(config, geometry, *solver);
  solver->Preprocessing(&geometry, testCase.solver, &config, MESH_0, 0, RUNTIME_FLOW_SYS, false);
  cout.rdbuf(testCase.origBuf);

  /*--- The per-point accessors are not const. ---*/
  auto& pointNodes = *static_cast<CEulerVariable*>(solver->GetNodes());
  const CEulerVariable& nodes = pointNodes;
  const unsigned short marker = 0;
  const auto nVertex = geometry.GetnVertex(marker);
  const auto nPrimVar = solver->GetnPrimVar();
  REQUIRE(nVertex > 0);

  /*--- Ghost states: the interior state with different pressure and velocity at the same temperature. ---*/
  const su2double gamma = config.GetGamma(), gasConst = config.GetGasConstantND();
  const su2double cp = gamma * gasConst / (gamma - 1);
  su2activematrix ghost(nVertex, nPrimVar), ghostNormal(nVertex, nDim), ghostCoord(nVertex, nDim);
  su2vector<unsigned long> ghostPoint(nVertex);
  for (auto iVertex = 0ul; iVertex < nVertex; ++iVertex) {
    const auto* vertex = geometry.vertex[marker][iVertex];
    const auto iPoint = vertex->GetNode();
    const auto* v = pointNodes.GetPrimitive(iPoint);
    for (auto iVar = 0u; iVar < nPrimVar; ++iVar) ghost(iVertex, iVar) = v[iVar];
    su2double vel2 = 0;
    for (auto iDim = 0u; iDim < nDim; ++iDim) {
      ghost(iVertex, iDim + 1) = v[iDim + 1] * (1.1 - 0.05 * iDim) + 0.02 * v[nDim + 4];
      vel2 += pow(ghost(iVertex, iDim + 1), 2);
    }
    ghost(iVertex, nDim + 1) = v[nDim + 1] * (1.05 + 0.01 * (iVertex % 3));
    ghost(iVertex, nDim + 2) = ghost(iVertex, nDim + 1) / (gasConst * v[0]);
    ghost(iVertex, nDim + 3) = cp * v[0] + 0.5 * vel2;

    ghostPoint[iVertex] = iPoint;
    for (auto iDim = 0u; iDim < nDim; ++iDim) ghostNormal(iVertex, iDim) = -vertex->GetNormal(iDim);
    GeometryToolbox::PointPointReflect(nDim, geometry.nodes->GetCoord(vertex->GetNormalNeighbor()),
                                       geometry.nodes->GetCoord(iPoint), ghostCoord[iVertex]);
  }

  /*--- Kernel. ---*/
  int iMesh = MESH_0;
  const CVariable* turbVars = nullptr;
  using Visc = CCompressibleViscousFlux<nDim, su2double>;
  const CFlowBoundaryKernel<Scheme<Visc> > kernel(config, iMesh, turbVars);
  const CFlowBoundarySides sides{nodes, geometry, {nodes, ghost, ghostPoint.data()}, ghostNormal, ghostCoord};

  auto& vector = solver->linSysRes;
  auto& matrix = solver->jacobian;
  auto flatten = [&]() {
    std::vector<passivedouble> values;
    for (auto iVertex = 0ul; iVertex < nVertex; ++iVertex) {
      const auto iPoint = ghostPoint[iVertex];
      for (auto iVar = 0ul; iVar < nVar; ++iVar) values.push_back(SU2_TYPE::GetValue(vector(iPoint, iVar)));
      auto block = matrix.GetBlockView(iPoint, iPoint);
      for (auto iVar = 0ul; iVar < nVar; ++iVar)
        for (auto jVar = 0ul; jVar < nVar; ++jVar) values.push_back(SU2_TYPE::GetValue(block(iVar, jVar)));
    }
    return values;
  };

  auto runKernel = [&](bool viscous) {
    CFlowFluxOptions opt;
    opt.implicit = true;
    opt.lowDissipation = false;
    opt.viscous = viscous;
    opt.correctGradient = false;
    vector.SetValZero();
    matrix.SetValZero();
    for (auto iVertex = 0ul; iVertex < nVertex; ++iVertex) kernel.ComputeResidual(iVertex, sides, opt, vector, matrix);
    return flatten();
  };

  /*--- CNumerics, as in the solver (the MSW sensor of the ghost is that of the interior, as in the kernel). ---*/
  std::unique_ptr<CNumerics> conv(CreateUpwindFlowNumerics(upwind, nDim, nVar, true, false, &config));
  CAvgGradFlow visc(nDim, nVar, false, &config);

  auto runNumerics = [&](bool viscous) {
    vector.SetValZero();
    matrix.SetValZero();
    for (auto iVertex = 0ul; iVertex < nVertex; ++iVertex) {
      const auto* vertex = geometry.vertex[marker][iVertex];
      const auto iPoint = vertex->GetNode();
      conv->SetNormal(ghostNormal[iVertex]);
      conv->SetPrimitive(pointNodes.GetPrimitive(iPoint), ghost[iVertex]);
      conv->SetSensor(pointNodes.GetSensor(iPoint), pointNodes.GetSensor(iPoint));
      auto residual = conv->ComputeResidual(&config);
      vector.AddBlock(iPoint, residual);
      matrix.AddBlock2Diag(iPoint, residual.jacobianI);
      if (!viscous) continue;
      visc.SetNormal(ghostNormal[iVertex]);
      visc.SetCoord(geometry.nodes->GetCoord(iPoint), ghostCoord[iVertex]);
      visc.SetPrimitive(pointNodes.GetPrimitive(iPoint), ghost[iVertex]);
      visc.SetPrimVarGradient(pointNodes.GetGradientPrimitive(iPoint), pointNodes.GetGradientPrimitive(iPoint));
      const auto viscResidual = visc.ComputeResidual(&config);
      vector.SubtractBlock(iPoint, viscResidual);
      matrix.SubtractBlock2Diag(iPoint, viscResidual.jacobianI);
    }
    return flatten();
  };

  /*--- The convective part, and the viscous part alone (it is much smaller). ---*/
  auto kernelValues = runKernel(false);
  auto numericsValues = runNumerics(false);
  if (viscous) {
    const auto kernelVisc = runKernel(true);
    const auto numericsVisc = runNumerics(true);
    for (size_t i = 0; i < kernelValues.size(); ++i) {
      kernelValues[i] = kernelVisc[i] - kernelValues[i];
      numericsValues[i] = numericsVisc[i] - numericsValues[i];
    }
  }
  REQUIRE(kernelValues.size() == numericsValues.size());

  passivedouble maxAbs = 0;
  for (auto x : numericsValues) {
    REQUIRE(std::isfinite(x));
    maxAbs = std::max(maxAbs, std::abs(x));
  }
  REQUIRE(maxAbs > 0);

  /*--- The implementations differ in the order of operations. ---*/
  const passivedouble tol = 1e-10 * maxAbs;
  size_t nDiff = 0;
  passivedouble maxDiff = 0;
  for (size_t i = 0; i < kernelValues.size(); ++i) {
    const auto diff = std::abs(kernelValues[i] - numericsValues[i]);
    nDiff += diff > tol;
    maxDiff = std::max(maxDiff, diff);
  }
  INFO("max difference " << maxDiff << " of max value " << maxAbs);
  CHECK(nDiff == 0);
}

}  // namespace

TEST_CASE("Boundary flow kernels give the fluxes of CNumerics", "[NumericsSIMD]") {
  for (const bool viscous : {false, true}) {
    DYNAMIC_SECTION("Roe, viscous " << viscous) {
      CompareBoundaryKernels<CRoeScheme>("CONV_NUM_METHOD_FLOW= ROE\n", UPWIND::ROE, viscous);
    }
    DYNAMIC_SECTION("L2Roe, viscous " << viscous) {
      CompareBoundaryKernels<CRoeScheme>("CONV_NUM_METHOD_FLOW= L2ROE\n", UPWIND::L2ROE, viscous);
    }
    DYNAMIC_SECTION("LMRoe, viscous " << viscous) {
      CompareBoundaryKernels<CRoeScheme>("CONV_NUM_METHOD_FLOW= LMROE\n", UPWIND::LMROE, viscous);
    }
    DYNAMIC_SECTION("HLLC, viscous " << viscous) {
      CompareBoundaryKernels<CHLLCScheme>("CONV_NUM_METHOD_FLOW= HLLC\n", UPWIND::HLLC, viscous);
    }
    DYNAMIC_SECTION("MSW, viscous " << viscous) {
      CompareBoundaryKernels<CMSWScheme>("CONV_NUM_METHOD_FLOW= MSW\n", UPWIND::MSW, viscous);
    }
    DYNAMIC_SECTION("Roe of centered schemes, viscous " << viscous) {
      CompareBoundaryKernels<CRoeScheme>("CONV_NUM_METHOD_FLOW= JST\n", UPWIND::ROE, viscous);
    }
  }
}

TEST_CASE("Scalar and SIMD versions of the flow kernels give the same fluxes", "[NumericsSIMD]") {
  const std::string muscl = "MUSCL_FLOW= YES\nSLOPE_LIMITER_FLOW= VENKATAKRISHNAN\n";

  SECTION("Roe") { CompareKernels<CRoeScheme>("CONV_NUM_METHOD_FLOW= ROE\n" + muscl); }
  SECTION("Roe with low-Mach correction") {
    CompareKernels<CRoeScheme>("CONV_NUM_METHOD_FLOW= ROE\nLOW_MACH_CORR= YES\n" + muscl);
  }
  SECTION("L2Roe") { CompareKernels<CRoeScheme>("CONV_NUM_METHOD_FLOW= L2ROE\n" + muscl); }
  SECTION("LMRoe") { CompareKernels<CRoeScheme>("CONV_NUM_METHOD_FLOW= LMROE\n" + muscl); }
  SECTION("HLLC") { CompareKernels<CHLLCScheme>("CONV_NUM_METHOD_FLOW= HLLC\n" + muscl); }
  SECTION("MSW") { CompareKernels<CMSWScheme>("CONV_NUM_METHOD_FLOW= MSW\n" + muscl); }
  SECTION("JST") { CompareKernels<CJSTScheme>("CONV_NUM_METHOD_FLOW= JST\n"); }
  SECTION("JST_KE") { CompareKernels<CJSTkeScheme>("CONV_NUM_METHOD_FLOW= JST_KE\n"); }
  SECTION("JST_MAT") { CompareKernels<CJSTmatScheme>("CONV_NUM_METHOD_FLOW= JST_MAT\n"); }
  SECTION("Lax-Friedrich") { CompareKernels<CLaxScheme>("CONV_NUM_METHOD_FLOW= LAX-FRIEDRICH\n"); }
}
