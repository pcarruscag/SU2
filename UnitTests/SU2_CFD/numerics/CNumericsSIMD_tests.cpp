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
#include "../../../SU2_CFD/include/numerics_simd/flow/convection/ausm_slau.hpp"
#include "../../../SU2_CFD/include/numerics_simd/flow/convection/centered.hpp"
#include "../../../SU2_CFD/include/numerics_simd/flow/convection/real_gas.hpp"
#include "../../../SU2_CFD/include/numerics_simd/flow/diffusion/viscous_fluxes.hpp"
#include "../../../SU2_CFD/include/numerics_simd/flow/convection/incompressible.hpp"
#include "../../../SU2_CFD/include/numerics_simd/flow/diffusion/inc_viscous_flux.hpp"
#include "../../../SU2_CFD/include/numerics_simd/CNumericsSIMDKernel.hpp"
#include "../../../SU2_CFD/include/limiters/CLimiterDetails.hpp"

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
 * \brief Checks the consistency of the boundary kernels (see CFVMFlowSolverBase::BoundaryFluxResidual) on all the
 * vertices of the first marker: with ghost states equal to the interior states, the convective flux is the exact
 * (projected) flux of the interior state, and the viscous flux is finite.
 */
template <template <class> class Scheme>
void CheckBoundaryKernels(const std::string& options, bool viscous) {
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

  const auto& nodes = *static_cast<const CEulerVariable*>(solver->GetNodes());
  const unsigned short marker = 0;
  const auto nVertex = geometry.GetnVertex(marker);
  const auto nPrimVar = solver->GetnPrimVar();
  REQUIRE(nVertex > 0);

  /*--- Ghost states equal to the interior states. ---*/
  su2activematrix ghost(nVertex, nPrimVar), ghostNormal(nVertex, nDim), ghostCoord(nVertex, nDim);
  su2vector<unsigned long> ghostPoint(nVertex);
  for (auto iVertex = 0ul; iVertex < nVertex; ++iVertex) {
    const auto* vertex = geometry.vertex[marker][iVertex];
    const auto iPoint = vertex->GetNode();
    for (auto iVar = 0u; iVar < nPrimVar; ++iVar) ghost(iVertex, iVar) = nodes.GetPrimitive()(iPoint, iVar);
    ghostPoint[iVertex] = iPoint;
    for (auto iDim = 0u; iDim < nDim; ++iDim) ghostNormal(iVertex, iDim) = -vertex->GetNormal(iDim);
    GeometryToolbox::PointPointReflect(nDim, geometry.nodes->GetCoord(vertex->GetNormalNeighbor()),
                                       geometry.nodes->GetCoord(iPoint), ghostCoord[iVertex]);
  }

  int iMesh = MESH_0;
  const CVariable* turbVars = nullptr;
  using Visc = CCompressibleViscousFlux<nDim, su2double>;
  const CFlowBoundaryKernel<Scheme<Visc> > kernel(config, iMesh, turbVars);
  const su2activematrix ghostSecondary;  // ideal gas
  const CFlowBoundarySides sides{
      nodes, geometry, {nodes, ghost, ghostSecondary, ghostPoint.data()}, ghostNormal, ghostCoord};
  CFlowFluxOptions opt;
  opt.implicit = true;
  opt.lowDissipation = false;
  opt.viscous = viscous;
  opt.correctGradient = false;

  passivedouble maxAbs = 0, maxDiff = 0;
  for (auto iVertex = 0ul; iVertex < nVertex; ++iVertex) {
    su2double flux[nVar] = {}, jac[nVar * nVar] = {};
    kernel.ComputeFlux(iVertex, sides, opt, flux, jac);
    for (auto k = 0u; k < nVar * nVar; ++k) REQUIRE(std::isfinite(SU2_TYPE::GetValue(jac[k])));

    /*--- Exact flux of the interior state. ---*/
    const auto* v = &ghost(iVertex, 0);
    const su2double rho = v[nDim + 2], p = v[nDim + 1], h = v[nDim + 3];
    su2double mdot = 0;
    for (auto iDim = 0u; iDim < nDim; ++iDim) mdot += rho * v[iDim + 1] * ghostNormal(iVertex, iDim);
    su2double exact[nVar] = {mdot};
    for (auto iDim = 0u; iDim < nDim; ++iDim) exact[iDim + 1] = mdot * v[iDim + 1] + p * ghostNormal(iVertex, iDim);
    exact[nDim + 1] = mdot * h;

    for (auto iVar = 0u; iVar < nVar; ++iVar) {
      const auto value = SU2_TYPE::GetValue(flux[iVar]);
      REQUIRE(std::isfinite(value));
      maxAbs = std::max(maxAbs, std::abs(SU2_TYPE::GetValue(exact[iVar])));
      if (!viscous) maxDiff = std::max(maxDiff, std::abs(value - SU2_TYPE::GetValue(exact[iVar])));
    }
  }
  REQUIRE(maxAbs > 0);
  INFO("max difference " << maxDiff << " of max value " << maxAbs);
  CHECK(maxDiff <= 1e-12 * maxAbs);
}

constexpr unsigned short N_DIM = 3, N_VAR = N_DIM + 2;

/*!
 * \brief The first marker of the test case with ghost states for the boundary kernels, for an ideal gas (smooth,
 * non-uniform flow) or a real gas (Peng-Robinson, uniform flow, the ghost states are made non-uniform).
 */
struct CBoundaryCase {
  UnitQuadTestCase testCase;
  CConfig* config = nullptr;
  CGeometry* geometry = nullptr;
  CSolver* solver = nullptr;
  CEulerVariable* nodes = nullptr;
  CFluidModel* fluidModel = nullptr;
  const unsigned short marker = 0;
  unsigned long nVertex = 0;
  unsigned short nPrimVar = 0;
  su2activematrix ghost, ghostNormal, ghostCoord, ghostSecondary;
  su2vector<unsigned long> ghostPoint;

  CBoundaryCase(const std::string& options, bool realGas) {
    testCase.AddOption(options);
    if (realGas) {
      testCase.AddOption(
          "FLUID_MODEL= PR_GAS\nGAMMA_VALUE= 1.0165\nGAS_CONSTANT= 35.23\nCRITICAL_TEMPERATURE= 564.1\n"
          "CRITICAL_PRESSURE= 1415000.0\nACENTRIC_FACTOR= 0.529\nFREESTREAM_PRESSURE= 13.0E+5\n"
          "FREESTREAM_TEMPERATURE= 592.295\nREF_DIMENSIONALIZATION= DIMENSIONAL\n"
          "CONDUCTIVITY_MODEL= CONSTANT_CONDUCTIVITY\nTHERMAL_CONDUCTIVITY_CONSTANT= 0.03");
      /*--- The verification solution of the test case is for an ideal gas. ---*/
      const std::string mms = "KIND_VERIFICATION_SOLUTION=MMS_NS_UNIT_QUAD\n";
      const auto pos = testCase.configOptions.find(mms);
      REQUIRE(pos != std::string::npos);
      testCase.configOptions.erase(pos, mms.size());
    }
    testCase.InitConfig();
    testCase.InitGeometry();
    testCase.InitSolver();

    config = testCase.config.get();
    geometry = testCase.geometry.get();
    solver = testCase.solver[FLOW_SOL];
    REQUIRE(geometry->GetnDim() == N_DIM);

    cout.rdbuf(nullptr);
    if (!realGas) SetNonUniformFlow(*config, *geometry, *solver);
    solver->Preprocessing(geometry, testCase.solver, config, MESH_0, 0, RUNTIME_FLOW_SYS, false);
    cout.rdbuf(testCase.origBuf);

    nodes = static_cast<CEulerVariable*>(solver->GetNodes());
    fluidModel = solver->GetFluidModel();
    nVertex = geometry->GetnVertex(marker);
    nPrimVar = solver->GetnPrimVar();
    REQUIRE(nVertex > 0);

    ghost.resize(nVertex, nPrimVar);
    ghostNormal.resize(nVertex, N_DIM);
    ghostCoord.resize(nVertex, N_DIM);
    ghostSecondary.resize(nVertex, realGas ? nodes->GetSecondary().cols() : 0);
    ghostPoint.resize(nVertex);
    for (auto iVertex = 0ul; iVertex < nVertex; ++iVertex) {
      const auto* vertex = geometry->vertex[marker][iVertex];
      const auto iPoint = vertex->GetNode();
      ghostPoint[iVertex] = iPoint;
      for (auto iDim = 0u; iDim < N_DIM; ++iDim) ghostNormal(iVertex, iDim) = -vertex->GetNormal(iDim);
      GeometryToolbox::PointPointReflect(N_DIM, geometry->nodes->GetCoord(vertex->GetNormalNeighbor()),
                                         geometry->nodes->GetCoord(iPoint), ghostCoord[iVertex]);
      SetGhost(iVertex, iPoint, 0.0);
    }
  }

  /*!
   * \brief Ghost state of a vertex from the state of a point, with its velocity, pressure, and density changed by a
   * relative amount (that varies with the vertex), and the other primitives and secondaries from the fluid model.
   */
  void SetGhost(unsigned long iVertex, unsigned long iPoint, passivedouble delta) {
    const auto* v = nodes->GetPrimitive(iPoint);
    for (auto iVar = 0u; iVar < nPrimVar; ++iVar) ghost(iVertex, iVar) = v[iVar];
    const unsigned short vel = 1;  // the primitives are T, velocity, P, rho, h, c, ...
    su2double vel2 = 0, speed2 = 0;
    for (auto iDim = 0u; iDim < N_DIM; ++iDim) speed2 += pow(v[vel + iDim], 2);
    const su2double scale = sqrt(speed2) + v[N_DIM + 4];
    for (auto iDim = 0u; iDim < N_DIM; ++iDim) {
      ghost(iVertex, vel + iDim) = v[vel + iDim] + delta * scale * (0.3 + 0.2 * iDim - 0.1 * (iVertex % 5));
      vel2 += pow(ghost(iVertex, vel + iDim), 2);
    }
    const su2double p = v[N_DIM + 1] * (1 + delta * (0.5 + 0.1 * (iVertex % 3)));
    const su2double rho = v[N_DIM + 2] * (1 - delta * (0.2 + 0.1 * (iVertex % 4)));
    fluidModel->SetTDStatePrho(p, rho);
    ghost(iVertex, 0) = fluidModel->GetTemperature();
    ghost(iVertex, N_DIM + 1) = p;
    ghost(iVertex, N_DIM + 2) = rho;
    ghost(iVertex, N_DIM + 3) = fluidModel->GetStaticEnergy() + p / rho + 0.5 * vel2;
    ghost(iVertex, N_DIM + 4) = fluidModel->GetSoundSpeed();
    if (ghostSecondary.cols() > 0) {
      ghostSecondary(iVertex, 0) = fluidModel->GetdPdrhoE();
      ghostSecondary(iVertex, 1) = fluidModel->GetdPdeRho();
    }
  }

  CFlowBoundarySides Sides() const {
    return {*nodes, *geometry, {*nodes, ghost, ghostSecondary, ghostPoint.data()}, ghostNormal, ghostCoord};
  }

  /*!
   * \brief Sets the conservative variables of a point, and recomputes its primitive and secondary variables.
   */
  void SetSolution(unsigned long iPoint, const su2double* solution) {
    for (auto iVar = 0u; iVar < N_VAR; ++iVar) nodes->SetSolution(iPoint, iVar, solution[iVar]);
    REQUIRE(nodes->SetPrimVar(iPoint, fluidModel));
    nodes->SetSecondaryVar(iPoint, fluidModel);
  }
};

/*!
 * \brief Inviscid options of the boundary kernels.
 */
CFlowFluxOptions InviscidOptions(bool implicit) {
  CFlowFluxOptions opt;
  opt.implicit = implicit;
  opt.lowDissipation = false;
  opt.viscous = false;
  opt.correctGradient = false;
  return opt;
}

/*!
 * \brief Compares the Jacobians (w.r.t. the conservative variables of the interior point) of a boundary kernel with
 * central finite differences of its flux. With a ghost state equal to the interior state (zero jump) the Jacobians of
 * the Roe-type schemes are exact, otherwise they are only exact for the accurate Jacobians of the AUSM family.
 */
template <class Kernel>
void CheckJacobians(CBoundaryCase& bc, const Kernel& kernel, bool zeroJump, passivedouble tol) {
  const auto opt = InviscidOptions(true);
  const auto nPoint = bc.geometry->GetnPoint();

  passivedouble maxAbs = 0, maxDiff = 0, maxFd = 0, maxAnalytic = 0;
  unsigned maxRow = 0, maxCol = 0;
  for (auto iVertex = 0ul; iVertex < bc.nVertex; ++iVertex) {
    const auto iPoint = bc.ghostPoint[iVertex];
    /*--- With a jump, the ghost is the (changed) state of another point. ---*/
    bc.SetGhost(iVertex, zeroJump ? iPoint : (iPoint + 7 * (iVertex + 1)) % nPoint, zeroJump ? 0.0 : 0.05);
    const auto sides = bc.Sides();

    su2double flux[N_VAR] = {}, jac[N_VAR * N_VAR] = {};
    kernel.ComputeFlux(iVertex, sides, opt, flux, jac);

    su2double solution[N_VAR], perturbed[N_VAR];
    for (auto iVar = 0u; iVar < N_VAR; ++iVar) solution[iVar] = bc.nodes->GetSolution(iPoint, iVar);
    su2double momentum = 0;
    for (auto iDim = 0u; iDim < N_DIM; ++iDim) momentum += fabs(solution[iDim + 1]);

    for (auto jVar = 0u; jVar < N_VAR; ++jVar) {
      const bool isMomentum = (jVar > 0 && jVar <= N_DIM);
      const su2double step = 1e-6 * fmax(fabs(solution[jVar]), isMomentum ? momentum + 1e-3 * solution[0] : 0.0);
      su2double fluxP[N_VAR] = {}, fluxM[N_VAR] = {}, dummy[N_VAR * N_VAR] = {};
      for (const int sign : {1, -1}) {
        for (auto iVar = 0u; iVar < N_VAR; ++iVar) perturbed[iVar] = solution[iVar];
        perturbed[jVar] += sign * step;
        bc.SetSolution(iPoint, perturbed);
        kernel.ComputeFlux(iVertex, sides, opt, sign > 0 ? fluxP : fluxM, dummy);
      }
      bc.SetSolution(iPoint, solution);

      for (auto iVar = 0u; iVar < N_VAR; ++iVar) {
        const auto fd = SU2_TYPE::GetValue((fluxP[iVar] - fluxM[iVar]) / (2 * step));
        const auto analytic = SU2_TYPE::GetValue(jac[iVar * N_VAR + jVar]);
        REQUIRE(std::isfinite(analytic));
        /*--- Relative to the scale of the column (the variables have different units). ---*/
        maxAbs = std::max(maxAbs, std::abs(fd) * SU2_TYPE::GetValue(step));
        const auto diff = std::abs(fd - analytic) * SU2_TYPE::GetValue(step);
        if (diff > maxDiff) {
          maxDiff = diff;
          maxRow = iVar;
          maxCol = jVar;
          maxFd = fd;
          maxAnalytic = analytic;
        }
      }
    }
  }
  REQUIRE(maxAbs > 0);
  INFO("max difference " << maxDiff << " of max value " << maxAbs << " (scaled by the steps), at row " << maxRow
                         << " column " << maxCol << ": finite differences " << maxFd << ", kernel " << maxAnalytic);
  CHECK(maxDiff <= tol * maxAbs);
}

/*!
 * \brief Exact projected flux of a primitive state.
 */
void ExactFlux(const su2double* v, const su2double* normal, su2double* flux) {
  const su2double rho = v[N_DIM + 2], p = v[N_DIM + 1], h = v[N_DIM + 3];
  su2double mdot = 0;
  for (auto iDim = 0u; iDim < N_DIM; ++iDim) mdot += rho * v[iDim + 1] * normal[iDim];
  flux[0] = mdot;
  for (auto iDim = 0u; iDim < N_DIM; ++iDim) flux[iDim + 1] = mdot * v[iDim + 1] + p * normal[iDim];
  flux[N_DIM + 1] = mdot * h;
}

/*!
 * \brief For small jumps, the explicit (wave amplitudes) and implicit (P |Lambda| P^-1 dU) forms of the dissipation of
 * the real gas Roe scheme agree to second order, so their difference relative to the dissipation is first order.
 */
passivedouble RealGasRoeFormsDifference(passivedouble delta) {
  const std::string options = "CONV_NUM_METHOD_FLOW= ROE\nENTROPY_FIX_COEFF= 0.0\n";
  CBoundaryCase implicitCase(options + "TIME_DISCRE_FLOW= EULER_IMPLICIT", true);
  CBoundaryCase explicitCase(options + "TIME_DISCRE_FLOW= EULER_EXPLICIT", true);

  int iMesh = MESH_0;
  const CVariable* turbVars = nullptr;
  using Kernel = CFlowBoundaryKernel<CRealGasRoeScheme<CNoViscousFlux<N_DIM, su2double> > >;
  CFluidModel* const* modelsI = &implicitCase.fluidModel;
  CFluidModel* const* modelsE = &explicitCase.fluidModel;
  const Kernel implicitKernel(*implicitCase.config, iMesh, turbVars, modelsI);
  const Kernel explicitKernel(*explicitCase.config, iMesh, turbVars, modelsE);
  const auto opt = InviscidOptions(false);

  passivedouble maxDissipation = 0, maxDiff = 0;
  for (auto iVertex = 0ul; iVertex < implicitCase.nVertex; ++iVertex) {
    implicitCase.SetGhost(iVertex, implicitCase.ghostPoint[iVertex], delta);
    explicitCase.SetGhost(iVertex, explicitCase.ghostPoint[iVertex], delta);

    su2double fluxI[N_VAR] = {}, fluxE[N_VAR] = {}, jac[N_VAR * N_VAR] = {};
    implicitKernel.ComputeFlux(iVertex, implicitCase.Sides(), opt, fluxI, jac);
    explicitKernel.ComputeFlux(iVertex, explicitCase.Sides(), opt, fluxE, jac);

    su2double fluxInt[N_VAR], fluxGhost[N_VAR];
    ExactFlux(implicitCase.nodes->GetPrimitive(implicitCase.ghostPoint[iVertex]), implicitCase.ghostNormal[iVertex],
              fluxInt);
    ExactFlux(implicitCase.ghost[iVertex], implicitCase.ghostNormal[iVertex], fluxGhost);

    for (auto iVar = 0u; iVar < N_VAR; ++iVar) {
      const auto central = SU2_TYPE::GetValue(0.5 * (fluxInt[iVar] + fluxGhost[iVar]));
      maxDissipation = std::max(maxDissipation, std::abs(SU2_TYPE::GetValue(fluxI[iVar]) - central));
      maxDiff = std::max(maxDiff, std::abs(SU2_TYPE::GetValue(fluxI[iVar] - fluxE[iVar])));
    }
  }
  REQUIRE(maxDissipation > 0);
  return maxDiff / maxDissipation;
}

/*!
 * \brief Incompressible (artificial compressibility) flow on the unit box, with the energy equation and a variable
 * density, and a smooth non-uniform flow whose gradients and limiters are computed by the solver.
 */
struct CIncCase {
  UnitQuadTestCase testCase;

  static constexpr const char* VARIABLE_DENSITY =
      "INC_ENERGY_EQUATION= YES\nINC_DENSITY_MODEL= VARIABLE\nFLUID_MODEL= INC_IDEAL_GAS";
  static constexpr const char* CONSTANT_DENSITY =
      "INC_ENERGY_EQUATION= NO\nINC_DENSITY_MODEL= CONSTANT\nFLUID_MODEL= CONSTANT_DENSITY";

  /*! \brief Smooth non-uniform flow, the uniform initial conditions, or a linear flow (constant gradients). */
  enum class Field { SMOOTH, UNIFORM, LINEAR };

  /*--- Gradients of the velocity and of the enthalpy of the linear flow. ---*/
  const su2double linearGradVel[3][3] = {{0.3, -0.2, 0.1}, {0.15, 0.25, -0.1}, {-0.05, 0.2, -0.4}};
  su2double linearGradH[3] = {};

  explicit CIncCase(const std::string& options, const std::string& thermo = VARIABLE_DENSITY,
                    Field field = Field::SMOOTH) {
    auto& s = testCase.configOptions;
    auto erase = [&](const std::string& line) { s.erase(s.find(line), line.size()); };
    erase("KIND_VERIFICATION_SOLUTION=MMS_NS_UNIT_QUAD\n");
    erase("INIT_OPTION=TD_CONDITIONS\n");
    erase("MACH_NUMBER=0.5\n");
    s.replace(s.find("SOLVER= NAVIER_STOKES"), 21, "SOLVER= INC_NAVIER_STOKES");
    testCase.AddOption(
        "INC_VELOCITY_INIT= (1.0, 0.3, 0.2)\nINC_TEMPERATURE_INIT= 300.0\nMU_CONSTANT= 0.01\n"
        "TIME_DISCRE_FLOW= EULER_IMPLICIT");
    if (options.find("CONV_NUM_METHOD_FLOW") == std::string::npos) testCase.AddOption("CONV_NUM_METHOD_FLOW= FDS");
    testCase.AddOption(thermo);
    testCase.AddOption(options);
    testCase.InitConfig();
    testCase.InitGeometry();
    testCase.InitSolver();

    auto& config = *testCase.config;
    auto& geometry = *testCase.geometry;
    auto* solver = testCase.solver[FLOW_SOL];
    auto* nodes = solver->GetNodes();
    const auto nDim = geometry.GetnDim();

    /*--- A few percent of the (nondimensional) initial temperature across the box. ---*/
    const su2double temperature = config.GetIncTemperatureInit() / config.GetTemperatureRef();
    const su2double linearGradT[] = {0.02 * temperature, 0.04 * temperature, -0.015 * temperature};
    for (auto iDim = 0u; iDim < nDim; ++iDim) linearGradH[iDim] = config.GetSpecificHeatCpND() * linearGradT[iDim];
    for (auto iPoint = 0ul; iPoint < geometry.GetnPoint() && field == Field::LINEAR; ++iPoint) {
      const auto* x = geometry.nodes->GetCoord(iPoint);
      nodes->SetSolution(iPoint, 0, nodes->GetSolution(iPoint, 0) + 0.2 * (x[0] - 0.5 * x[1] + 0.3 * x[2]));
      for (auto iDim = 0u; iDim < nDim; ++iDim) {
        const su2double vel =
            nodes->GetSolution(iPoint, iDim + 1) + GeometryToolbox::DotProduct(nDim, linearGradVel[iDim], x);
        nodes->SetSolution(iPoint, iDim + 1, vel);
      }
      if (config.GetEnergyEquation())
        nodes->SetSolution(iPoint, nDim + 1,
                           nodes->GetSolution(iPoint, nDim + 1) + GeometryToolbox::DotProduct(nDim, linearGradH, x));
    }
    for (auto iPoint = 0ul; iPoint < geometry.GetnPoint() && field == Field::SMOOTH; ++iPoint) {
      const auto* x = geometry.nodes->GetCoord(iPoint);
      nodes->SetSolution(iPoint, 0, nodes->GetSolution(iPoint, 0) + 0.2 * sin(3 * x[0] + 2 * x[1]) * cos(2 * x[2] + 1));
      for (auto iDim = 0u; iDim < nDim; ++iDim) {
        const su2double factor = 1 + 0.2 * sin(2 * x[(iDim + 1) % 3] + x[iDim] + iDim);
        nodes->SetSolution(iPoint, iDim + 1, factor * nodes->GetSolution(iPoint, iDim + 1));
      }
      const su2double factor = 1 + 0.05 * cos(2 * x[0] - x[1]) * sin(3 * x[2] + 0.5);
      nodes->SetSolution(iPoint, nDim + 1, factor * nodes->GetSolution(iPoint, nDim + 1));
    }
    nodes->SetOldSolution();
    cout.rdbuf(nullptr);
    solver->Preprocessing(&geometry, testCase.solver, &config, MESH_0, 0, RUNTIME_FLOW_SYS, false);
    cout.rdbuf(testCase.origBuf);
  }
};

/*!
 * \brief Mass flux of the faces of the pressure-based method, the flux of the mean velocity perturbed so that its
 * sign changes (the upwind side changes).
 */
template <class Normals>
su2activevector IncPBMassFluxes(CIncCase& c, const Normals& normals, const su2vector<unsigned long>& pointI,
                                const su2vector<unsigned long>& pointJ, unsigned short nDim, su2double amplitude) {
  const auto& nodes = *c.testCase.solver[FLOW_SOL]->GetNodes();
  su2activevector massFluxes(pointI.size());
  for (auto iFace = 0ul; iFace < pointI.size(); ++iFace) {
    const auto iPoint = pointI[iFace], jPoint = pointJ[iFace];
    su2double projVel = 0, area = 0;
    for (auto iDim = 0u; iDim < nDim; ++iDim) {
      const su2double meanVel = 0.5 * (nodes.GetPrimitive(iPoint, iDim + 1) + nodes.GetPrimitive(jPoint, iDim + 1));
      projVel += meanVel * normals[iFace][iDim];
      area += pow(normals[iFace][iDim], 2);
    }
    const su2double density = 0.5 * (nodes.GetPrimitive(iPoint, nDim + 2) + nodes.GetPrimitive(jPoint, nDim + 2));
    massFluxes[iFace] = density * projVel * (1 + 0.5 * sin(iFace)) - amplitude * sqrt(area) * cos(3.0 * iFace);
  }
  return massFluxes;
}

/*!
 * \brief Non-uniform grid velocity, for the cases with GRID_MOVEMENT= STEADY_TRANSLATION.
 */
void SetIncGridVelocity(CIncCase& c) {
  auto& geometry = *c.testCase.geometry;
  for (auto iPoint = 0ul; iPoint < geometry.GetnPoint(); ++iPoint) {
    const auto* x = geometry.nodes->GetCoord(iPoint);
    const su2double gridVel[] = {0.3 * x[1] - 0.1, 0.2 * x[2] + 0.4 * x[0], -0.25 * x[0] * x[1]};
    geometry.nodes->SetGridVel(iPoint, gridVel);
  }
}

/*!
 * \brief Exact projected flux of an incompressible primitive state, relative to a grid velocity. The artificial
 * compressibility method has the mass flux of the state and the pressure, the pressure-based method advects the
 * velocity and enthalpy with a given mass flux. Without the energy equation its flux is zero.
 */
void IncExactFlux(const su2double* v, const su2double* normal, const su2double* gridVel, const su2double* massFlux,
                  bool energy, su2double* flux) {
  constexpr unsigned short nDim = 3;
  const CIncEulerVariable::CIndices<unsigned short> idx(nDim, 0);
  su2double mdot = 0;
  for (auto iDim = 0u; iDim < nDim; ++iDim)
    mdot += v[idx.Density()] * (v[idx.Velocity() + iDim] - gridVel[iDim]) * normal[iDim];
  if (massFlux) mdot = *massFlux;
  flux[0] = mdot;
  for (auto iDim = 0u; iDim < nDim; ++iDim) {
    flux[iDim + 1] = mdot * v[idx.Velocity() + iDim] + (massFlux ? 0.0 : v[idx.Pressure()] * normal[iDim]);
  }
  flux[nDim + 1] = energy ? mdot * v[idx.Enthalpy()] : 0.0;
}

/*!
 * \brief In a uniform flow the dissipation, the reconstruction, and the viscous flux vanish, the flux of each edge
 * computed by an incompressible kernel is the exact flux (relative to the mean grid velocity of the edge).
 * \param[in] pb - Whether the kernel is of the pressure-based method (mass fluxes of mixed sign).
 */
template <class Kernel>
void CheckIncUniformFlow(CIncCase& c, bool pb) {
  auto& config = *c.testCase.config;
  auto& geometry = *c.testCase.geometry;
  const auto& nodes = *static_cast<CIncEulerVariable*>(c.testCase.solver[FLOW_SOL]->GetNodes());
  constexpr unsigned short nDim = 3, nVar = nDim + 2;
  REQUIRE(geometry.GetnDim() == nDim);

  const auto nEdge = geometry.GetnEdge();
  su2vector<unsigned long> pointI(nEdge), pointJ(nEdge);
  for (auto iEdge = 0ul; iEdge < nEdge; ++iEdge) {
    pointI[iEdge] = geometry.edges->GetNode(iEdge, 0);
    pointJ[iEdge] = geometry.edges->GetNode(iEdge, 1);
  }
  const auto massFluxes = IncPBMassFluxes(c, geometry.edges->GetNormal(), pointI, pointJ, nDim, 0.6);

  int iMesh = MESH_0;
  CIncFluxData data;
  if (pb) data.massFluxes = &massFluxes;
  const Kernel kernel(config, iMesh, data);
  const auto opt = kernel.InteriorOptions(config);
  const CFlowInteriorSides<CIncEulerVariable> sides{nodes, geometry};

  passivedouble maxFlux = 0, maxDiff = 0;
  for (auto iEdge = 0ul; iEdge < nEdge; ++iEdge) {
    su2double flux[nVar] = {};
    kernel.ComputeFlux(opt, iEdge, sides, [&](unsigned long, unsigned long, const auto& f, const auto&, const auto&) {
      for (auto iVar = 0u; iVar < nVar; ++iVar) flux[iVar] = f(iVar);
    });
    su2double gridVel[nDim] = {};
    if (config.GetDynamicGrid()) {
      for (auto iDim = 0u; iDim < nDim; ++iDim) {
        gridVel[iDim] =
            0.5 * (geometry.nodes->GetGridVel(pointI[iEdge])[iDim] + geometry.nodes->GetGridVel(pointJ[iEdge])[iDim]);
      }
    }
    const su2double mdot = massFluxes[iEdge];
    su2double exact[nVar];
    IncExactFlux(nodes.GetPrimitive()[pointI[iEdge]], geometry.edges->GetNormal(iEdge), gridVel, pb ? &mdot : nullptr,
                 config.GetEnergyEquation(), exact);
    for (auto iVar = 0u; iVar < nVar; ++iVar) {
      REQUIRE(std::isfinite(SU2_TYPE::GetValue(flux[iVar])));
      maxFlux = std::max(maxFlux, std::abs(SU2_TYPE::GetValue(exact[iVar])));
      maxDiff = std::max(maxDiff, std::abs(SU2_TYPE::GetValue(flux[iVar] - exact[iVar])));
    }
  }
  INFO("max flux " << maxFlux << " max difference " << maxDiff);
  REQUIRE(maxFlux > 0);
  CHECK(maxDiff <= 1e-12 * maxFlux);
}

/*!
 * \brief Ghost points of the first marker of an incompressible case (see CFVMFlowSolverBase::SetGhostState), with the
 * interior states, or with perturbed pressure, velocity, temperature, density and enthalpy, and the transport
 * properties of the interior (as the boundary conditions). The pressure-based method gives the mass flux of the
 * faces, the flow enters the domain through this marker, the perturbation makes some faces outflow.
 */
struct CIncBoundary {
  static constexpr unsigned short nDim = 3, nVar = nDim + 2, marker = 0;
  CIncCase& c;
  CIncEulerVariable& nodes;
  unsigned long nVertex;
  su2activematrix ghost, ghostNormal, ghostCoord;
  const su2activematrix ghostSecondary;
  su2vector<unsigned long> ghostPoint;
  su2activevector massFluxes;

  CIncBoundary(CIncCase& c_, bool perturbed)
      : c(c_), nodes(*static_cast<CIncEulerVariable*>(c.testCase.solver[FLOW_SOL]->GetNodes())) {
    const auto& geometry = *c.testCase.geometry;
    REQUIRE(geometry.GetnDim() == nDim);
    nVertex = geometry.GetnVertex(marker);
    REQUIRE(nVertex > 0);
    const auto nPrimVar = c.testCase.solver[FLOW_SOL]->GetnPrimVar();
    ghost.resize(nVertex, nPrimVar);
    ghostNormal.resize(nVertex, nDim);
    ghostCoord.resize(nVertex, nDim);
    ghostPoint.resize(nVertex);

    for (auto iVertex = 0ul; iVertex < nVertex; ++iVertex) {
      const auto* vertex = geometry.vertex[marker][iVertex];
      const auto iPoint = vertex->GetNode();
      const auto* x = geometry.nodes->GetCoord(iPoint);
      for (auto iVar = 0u; iVar < nPrimVar; ++iVar) ghost(iVertex, iVar) = nodes.GetPrimitive()(iPoint, iVar);
      if (perturbed) {
        ghost(iVertex, 0) += 0.3 * cos(2 * x[0] + x[1] - x[2]);
        for (auto iDim = 0u; iDim < nDim; ++iDim)
          ghost(iVertex, iDim + 1) *= 1 - 0.15 * sin(x[iDim] + 2 * x[(iDim + 2) % 3]);
        const su2double factor = 1 + 0.03 * sin(x[0] + x[1] + x[2]);
        for (auto iVar : {nDim + 1, nDim + 2, nDim + 3}) ghost(iVertex, iVar) *= factor;
      }
      ghostPoint[iVertex] = iPoint;
      for (auto iDim = 0u; iDim < nDim; ++iDim) ghostNormal(iVertex, iDim) = -vertex->GetNormal(iDim);
      GeometryToolbox::PointPointReflect(nDim, geometry.nodes->GetCoord(vertex->GetNormalNeighbor()),
                                         geometry.nodes->GetCoord(iPoint), ghostCoord[iVertex]);
    }
    massFluxes = IncPBMassFluxes(c, ghostNormal, ghostPoint, ghostPoint, nDim, 3.0);
  }

  CIncFlowBoundarySides Sides() const {
    return {nodes, *c.testCase.geometry, {nodes, ghost, ghostSecondary, ghostPoint.data()}, ghostNormal, ghostCoord};
  }

  /*!
   * \brief The FDS or pressure-based (upwind) boundary kernel, as created by the solver.
   */
  std::unique_ptr<const CIncFlowBoundaryNumerics> Kernel(bool pb) const {
    int iMesh = MESH_0;
    CIncFluxData data;
    if (pb) data.massFluxes = &massFluxes;
    using Viscous = CIncompressibleViscousFlux<nDim, su2double>;
    const auto& config = *c.testCase.config;
    if (pb) return std::make_unique<const CFlowBoundaryKernel<CIncPBUpwindScheme<Viscous> > >(config, iMesh, data);
    return std::make_unique<const CFlowBoundaryKernel<CIncFDSScheme<Viscous> > >(config, iMesh, data);
  }

  /*!
   * \brief Sets the solution (pressure, velocity, enthalpy) of a point, and recomputes its primitive variables.
   */
  void SetSolution(unsigned long iPoint, const su2double* solution) {
    for (auto iVar = 0u; iVar < nVar; ++iVar) nodes.SetSolution(iPoint, iVar, solution[iVar]);
    REQUIRE(nodes.SetPrimVar(iPoint, c.testCase.solver[FLOW_SOL]->GetFluidModel()));
  }
};

/*!
 * \brief With ghost states equal to the interior states, the flux of the boundary kernel is the exact flux, and its
 * Jacobian (w.r.t. the solution of the interior point) matches central finite differences of the flux, the upwind
 * dissipation of the FDS scheme does not depend on the states. The mass fluxes of the pressure-based method are
 * frozen, and its first row is not checked (the method discards it).
 * \param[in] viscous - Whether the viscous flux is added, then the flow must be uniform and the Jacobian is not checked
 * (it is approximate).
 */
void CheckIncBoundaryZeroJump(CIncCase& c, bool pb, passivedouble tol, bool viscous = false) {
  CIncBoundary bc(c, false);
  constexpr auto nDim = CIncBoundary::nDim, nVar = CIncBoundary::nVar;
  const auto& config = *c.testCase.config;
  const auto& geometry = *c.testCase.geometry;
  const auto kernelPtr = bc.Kernel(pb);
  const auto& kernel = *kernelPtr;
  const auto sides = bc.Sides();
  auto opt = InviscidOptions(true);
  opt.viscous = viscous;
  const CIncEulerVariable::CIndices<unsigned short> idx(nDim, 0);

  passivedouble maxFlux = 0, maxDiffFlux = 0, maxAbs = 0, maxDiff = 0, maxFd = 0, maxAnalytic = 0;
  unsigned maxRow = 0, maxCol = 0;
  for (auto iVertex = 0ul; iVertex < bc.nVertex; ++iVertex) {
    const auto iPoint = bc.ghostPoint[iVertex];
    su2double flux[nVar] = {}, jac[nVar * nVar] = {};
    kernel.ComputeFlux(iVertex, sides, opt, flux, jac);

    /*--- Exact flux. ---*/
    const su2double zero[nDim] = {};
    const su2double* gridVel = config.GetDynamicGrid() ? geometry.nodes->GetGridVel(iPoint) : zero;
    const su2double mdot = bc.massFluxes[iVertex];
    su2double exact[nVar];
    IncExactFlux(bc.nodes.GetPrimitive(iPoint), bc.ghostNormal[iVertex], gridVel, pb ? &mdot : nullptr,
                 config.GetEnergyEquation(), exact);
    for (auto iVar = 0u; iVar < nVar; ++iVar) {
      maxFlux = std::max(maxFlux, std::abs(SU2_TYPE::GetValue(exact[iVar])));
      maxDiffFlux = std::max(maxDiffFlux, std::abs(SU2_TYPE::GetValue(flux[iVar] - exact[iVar])));
    }
    if (viscous) continue;

    /*--- Finite differences, the steps are relative to the scale of each variable. ---*/
    su2double solution[nVar], perturbed[nVar];
    for (auto iVar = 0u; iVar < nVar; ++iVar) solution[iVar] = bc.nodes.GetSolution(iPoint, iVar);
    const su2double speed = sqrt(bc.nodes.GetVelocity2(iPoint));
    const su2double density = bc.nodes.GetPrimitive(iPoint, idx.Density());
    const su2double beta2 = bc.nodes.GetPrimitive(iPoint, idx.Beta());

    for (auto jVar = 0u; jVar < nVar; ++jVar) {
      su2double scale = fabs(solution[jVar]);
      if (jVar == 0) scale += density * speed * speed;
      if (jVar > 0 && jVar <= nDim) scale = speed;
      const su2double step = 1e-6 * scale;
      su2double fluxP[nVar] = {}, fluxM[nVar] = {}, dummy[nVar * nVar] = {};
      for (const int sign : {1, -1}) {
        for (auto iVar = 0u; iVar < nVar; ++iVar) perturbed[iVar] = solution[iVar];
        perturbed[jVar] += sign * step;
        bc.SetSolution(iPoint, perturbed);
        /*--- The artificial compressibility, the Jacobians are w.r.t. a density that depends on the pressure. ---*/
        if (jVar == 0) REQUIRE(!bc.nodes.SetDensity(iPoint, density + sign * step / beta2));
        kernel.ComputeFlux(iVertex, sides, opt, sign > 0 ? fluxP : fluxM, dummy);
      }
      bc.SetSolution(iPoint, solution);

      for (auto iVar = pb ? 1u : 0u; iVar < nVar; ++iVar) {
        const auto fd = SU2_TYPE::GetValue((fluxP[iVar] - fluxM[iVar]) / (2 * step));
        const auto analytic = SU2_TYPE::GetValue(jac[iVar * nVar + jVar]);
        REQUIRE(std::isfinite(analytic));
        maxAbs = std::max(maxAbs, std::abs(fd) * SU2_TYPE::GetValue(step));
        const auto diff = std::abs(fd - analytic) * SU2_TYPE::GetValue(step);
        if (diff > maxDiff) {
          maxDiff = diff;
          maxRow = iVar;
          maxCol = jVar;
          maxFd = fd;
          maxAnalytic = analytic;
        }
      }
    }
  }
  INFO("max flux " << maxFlux << " max difference " << maxDiffFlux);
  INFO("max Jacobian difference " << maxDiff << " of max value " << maxAbs << " (scaled by the steps), at row "
                                  << maxRow << " column " << maxCol << ": finite differences " << maxFd << ", kernel "
                                  << maxAnalytic);
  REQUIRE(maxFlux > 0);
  CHECK(maxDiffFlux <= 1e-12 * maxFlux);
  if (viscous) return;
  REQUIRE(maxAbs > 0);
  CHECK(maxDiff <= tol * maxAbs);
}

/*!
 * \brief In a linear flow, with exact (least squares) gradients, the viscous flux of each edge (the difference
 * between a kernel with and without the viscous decorator) is the exact flux of the Newtonian stress and of the
 * heat conduction (constant viscosity and Prandtl number).
 */
template <template <class> class Scheme>
void CheckIncLinearViscousFlux(CIncCase& c) {
  auto& config = *c.testCase.config;
  auto& geometry = *c.testCase.geometry;
  const auto& nodes = *static_cast<CIncEulerVariable*>(c.testCase.solver[FLOW_SOL]->GetNodes());
  constexpr unsigned short nDim = 3, nVar = nDim + 2;
  const CIncEulerVariable::CIndices<unsigned short> idx(nDim, 0);
  REQUIRE(geometry.GetnDim() == nDim);

  int iMesh = MESH_0;
  const CIncFluxData data;
  const Scheme<CIncompressibleViscousFlux<nDim, su2double> > viscous(config, iMesh, data);
  const Scheme<CNoViscousFlux<nDim, su2double> > inviscid(config, iMesh, data);
  const auto opt = viscous.InteriorOptions(config);
  const CFlowInteriorSides<CIncEulerVariable> sides{nodes, geometry};
  const bool energy = config.GetEnergyEquation();

  passivedouble maxFlux = 0, maxDiff = 0;
  for (auto iEdge = 0ul; iEdge < geometry.GetnEdge(); ++iEdge) {
    su2double fluxVisc[nVar] = {}, fluxInv[nVar] = {};
    auto copy = [&](su2double* out) {
      return [out](unsigned long, unsigned long, const auto& f, const auto&, const auto&) {
        for (auto iVar = 0u; iVar < nVar; ++iVar) out[iVar] = f(iVar);
      };
    };
    viscous.ComputeFlux(opt, iEdge, sides, copy(fluxVisc));
    inviscid.ComputeFlux(opt, iEdge, sides, copy(fluxInv));

    /*--- Exact flux, the transport properties and the specific heat are uniform. ---*/
    const auto* v = nodes.GetPrimitive()[geometry.edges->GetNode(iEdge, 0)];
    const auto* normal = geometry.edges->GetNormal(iEdge);
    const su2double mu = v[idx.LaminarViscosity()], k = v[idx.ThermalConductivity()];
    su2double gradVel[nDim][nDim], gradT[nDim], div = 0;
    for (auto iDim = 0u; iDim < nDim; ++iDim) {
      for (auto jDim = 0u; jDim < nDim; ++jDim) gradVel[iDim][jDim] = c.linearGradVel[iDim][jDim];
      gradT[iDim] = c.linearGradH[iDim] / v[idx.CpTotal()];
      div += gradVel[iDim][iDim];
    }
    su2double exact[nVar] = {};
    for (auto iDim = 0u; iDim < nDim; ++iDim) {
      for (auto jDim = 0u; jDim < nDim; ++jDim) {
        const su2double tau = mu * (gradVel[iDim][jDim] + gradVel[jDim][iDim]) - (iDim == jDim) * 2.0 / 3.0 * mu * div;
        exact[iDim + 1] -= tau * normal[jDim];
      }
      if (energy) exact[nDim + 1] -= k * gradT[iDim] * normal[iDim];
    }
    for (auto iVar = 0u; iVar < nVar; ++iVar) {
      const auto diff = SU2_TYPE::GetValue(fluxVisc[iVar] - fluxInv[iVar]);
      maxFlux = std::max(maxFlux, std::abs(SU2_TYPE::GetValue(exact[iVar])));
      maxDiff = std::max(maxDiff, std::abs(diff - SU2_TYPE::GetValue(exact[iVar])));
    }
  }
  INFO("max viscous flux " << maxFlux << " max difference " << maxDiff);
  REQUIRE(maxFlux > 0);
  CHECK(maxDiff <= 1e-10 * maxFlux);
}

}  // namespace

TEST_CASE("Boundary flow kernels are consistent", "[NumericsSIMD]") {
  for (const bool viscous : {false, true}) {
    DYNAMIC_SECTION("Roe, viscous " << viscous) {
      CheckBoundaryKernels<CRoeScheme>("CONV_NUM_METHOD_FLOW= ROE", viscous);
    }
    DYNAMIC_SECTION("L2Roe, viscous " << viscous) {
      CheckBoundaryKernels<CRoeScheme>("CONV_NUM_METHOD_FLOW= L2ROE", viscous);
    }
    DYNAMIC_SECTION("LMRoe, viscous " << viscous) {
      CheckBoundaryKernels<CRoeScheme>("CONV_NUM_METHOD_FLOW= LMROE", viscous);
    }
    DYNAMIC_SECTION("HLLC, viscous " << viscous) {
      CheckBoundaryKernels<CHLLCScheme>("CONV_NUM_METHOD_FLOW= HLLC", viscous);
    }
    DYNAMIC_SECTION("MSW, viscous " << viscous) {
      CheckBoundaryKernels<CMSWScheme>("CONV_NUM_METHOD_FLOW= MSW", viscous);
    }
    DYNAMIC_SECTION("Roe of centered schemes, viscous " << viscous) {
      CheckBoundaryKernels<CRoeScheme>("CONV_NUM_METHOD_FLOW= JST", viscous);
    }
    DYNAMIC_SECTION("AUSM, viscous " << viscous) {
      CheckBoundaryKernels<CAUSMScheme>("CONV_NUM_METHOD_FLOW= AUSM", viscous);
    }
    DYNAMIC_SECTION("AUSM+up, viscous " << viscous) {
      CheckBoundaryKernels<CAUSMPlusUpScheme>("CONV_NUM_METHOD_FLOW= AUSMPLUSUP", viscous);
    }
    DYNAMIC_SECTION("AUSM+up2, viscous " << viscous) {
      CheckBoundaryKernels<CAUSMPlusUp2Scheme>("CONV_NUM_METHOD_FLOW= AUSMPLUSUP2", viscous);
    }
    DYNAMIC_SECTION("SLAU, viscous " << viscous) {
      CheckBoundaryKernels<CSLAUScheme>("CONV_NUM_METHOD_FLOW= SLAU", viscous);
    }
    DYNAMIC_SECTION("SLAU2, viscous " << viscous) {
      CheckBoundaryKernels<CSLAUScheme>("CONV_NUM_METHOD_FLOW= SLAU2", viscous);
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

TEST_CASE("Jacobians of the boundary flow kernels match finite differences", "[NumericsSIMD]") {
  int iMesh = MESH_0;
  const CVariable* turbVars = nullptr;
  using Inviscid = CNoViscousFlux<N_DIM, su2double>;
  const std::string accurate = "\nUSE_ACCURATE_FLUX_JACOBIANS= YES";

  SECTION("Roe, zero jump") {
    CBoundaryCase bc("CONV_NUM_METHOD_FLOW= ROE", false);
    const CFlowBoundaryKernel<CRoeScheme<Inviscid> > kernel(*bc.config, iMesh, turbVars);
    CheckJacobians(bc, kernel, true, 1e-6);
  }
  SECTION("HLLC, zero jump") {
    CBoundaryCase bc("CONV_NUM_METHOD_FLOW= HLLC", false);
    const CFlowBoundaryKernel<CHLLCScheme<Inviscid> > kernel(*bc.config, iMesh, turbVars);
    CheckJacobians(bc, kernel, true, 1e-6);
  }
  SECTION("AUSM+up, analytical") {
    CBoundaryCase bc("CONV_NUM_METHOD_FLOW= AUSMPLUSUP" + accurate, false);
    const CFlowBoundaryKernel<CAUSMPlusUpScheme<Inviscid> > kernel(*bc.config, iMesh, turbVars);
    CheckJacobians(bc, kernel, false, 1e-6);
  }
  /*--- The accurate Jacobians of the other schemes are themselves finite differences. ---*/
  /*--- (AUSM only has the approximate Jacobians.) ---*/
  SECTION("SLAU, accurate") {
    CBoundaryCase bc("CONV_NUM_METHOD_FLOW= SLAU" + accurate, false);
    const CFlowBoundaryKernel<CSLAUScheme<Inviscid> > kernel(*bc.config, iMesh, turbVars);
    CheckJacobians(bc, kernel, false, 1e-4);
  }
  SECTION("AUSM+up2, accurate") {
    CBoundaryCase bc("CONV_NUM_METHOD_FLOW= AUSMPLUSUP2" + accurate, false);
    const CFlowBoundaryKernel<CAUSMPlusUp2Scheme<Inviscid> > kernel(*bc.config, iMesh, turbVars);
    CheckJacobians(bc, kernel, false, 1e-4);
  }
  SECTION("SLAU2, accurate") {
    CBoundaryCase bc("CONV_NUM_METHOD_FLOW= SLAU2" + accurate, false);
    const CFlowBoundaryKernel<CSLAUScheme<Inviscid> > kernel(*bc.config, iMesh, turbVars);
    CheckJacobians(bc, kernel, false, 1e-4);
  }
  SECTION("Real gas Roe, zero jump") {
    CBoundaryCase bc("CONV_NUM_METHOD_FLOW= ROE\nTIME_DISCRE_FLOW= EULER_IMPLICIT", true);
    CFluidModel* const* models = &bc.fluidModel;
    const CFlowBoundaryKernel<CRealGasRoeScheme<Inviscid> > kernel(*bc.config, iMesh, turbVars, models);
    CheckJacobians(bc, kernel, true, 1e-6);
  }
  SECTION("Real gas HLLC, zero jump") {
    CBoundaryCase bc("CONV_NUM_METHOD_FLOW= HLLC\nTIME_DISCRE_FLOW= EULER_IMPLICIT", true);
    CFluidModel* const* models = &bc.fluidModel;
    const CFlowBoundaryKernel<CRealGasHLLCScheme<Inviscid> > kernel(*bc.config, iMesh, turbVars, models);
    CheckJacobians(bc, kernel, true, 1e-6);
  }
}

TEST_CASE("Explicit and implicit forms of the real gas Roe scheme are consistent", "[NumericsSIMD]") {
  /*--- The relative difference is first order in the jump (it was of order 1 with the 3D wave amplitudes that were
   * not weighted by the normal). ---*/
  const auto diff1 = RealGasRoeFormsDifference(1e-3);
  const auto diff2 = RealGasRoeFormsDifference(1e-4);
  INFO("relative differences " << diff1 << " and " << diff2);
  CHECK(diff1 < 0.05);
  CHECK(diff2 < 0.25 * diff1);
}

TEST_CASE("Incompressible kernels give the exact flux of a uniform flow", "[NumericsSIMD]") {
  using Viscous = CIncompressibleViscousFlux<3, su2double>;
  const auto uniform = CIncCase::Field::UNIFORM;
  const std::string muscl = "MUSCL_FLOW= YES\nSLOPE_LIMITER_FLOW= VENKATAKRISHNAN\n";

  SECTION("FDS") {
    CIncCase c(muscl, CIncCase::VARIABLE_DENSITY, uniform);
    CheckIncUniformFlow<CIncFDSScheme<Viscous> >(c, false);
  }
  SECTION("FDS, constant density, no energy equation") {
    CIncCase c(muscl, CIncCase::CONSTANT_DENSITY, uniform);
    CheckIncUniformFlow<CIncFDSScheme<Viscous> >(c, false);
  }
  SECTION("FDS, grid motion") {
    CIncCase c(muscl + "GRID_MOVEMENT= STEADY_TRANSLATION", CIncCase::VARIABLE_DENSITY, uniform);
    SetIncGridVelocity(c);
    CheckIncUniformFlow<CIncFDSScheme<Viscous> >(c, false);
  }
  SECTION("JST") {
    CIncCase c("CONV_NUM_METHOD_FLOW= JST", CIncCase::VARIABLE_DENSITY, uniform);
    CheckIncUniformFlow<CIncJSTScheme<Viscous> >(c, false);
  }
  SECTION("JST, grid motion") {
    CIncCase c("CONV_NUM_METHOD_FLOW= JST\nGRID_MOVEMENT= STEADY_TRANSLATION", CIncCase::VARIABLE_DENSITY, uniform);
    SetIncGridVelocity(c);
    CheckIncUniformFlow<CIncJSTScheme<Viscous> >(c, false);
  }
  SECTION("LD2") {
    CIncCase c("CONV_NUM_METHOD_FLOW= LD2", CIncCase::CONSTANT_DENSITY, uniform);
    CheckIncUniformFlow<CIncJSTScheme<Viscous> >(c, false);
  }
  SECTION("Lax-Friedrichs") {
    CIncCase c("CONV_NUM_METHOD_FLOW= LAX-FRIEDRICH", CIncCase::VARIABLE_DENSITY, uniform);
    CheckIncUniformFlow<CIncLaxScheme<Viscous> >(c, false);
  }
  SECTION("Pressure-based upwind") {
    CIncCase c(muscl, CIncCase::VARIABLE_DENSITY, uniform);
    CheckIncUniformFlow<CIncPBUpwindScheme<Viscous> >(c, true);
  }
  SECTION("Pressure-based central") {
    CIncCase c("MUSCL_FLOW= YES", CIncCase::VARIABLE_DENSITY, uniform);
    CheckIncUniformFlow<CIncPBCentralScheme<Viscous> >(c, true);
  }
  for (const bool pb : {false, true}) {
    DYNAMIC_SECTION("Boundary, viscous, pressure-based " << pb) {
      CIncCase c("MUSCL_FLOW= NO", CIncCase::VARIABLE_DENSITY, uniform);
      CheckIncBoundaryZeroJump(c, pb, 0.0, true);
    }
  }
}

TEST_CASE("Incompressible boundary kernels are consistent, with exact Jacobians at zero jump", "[NumericsSIMD]") {
  for (const bool pb : {false, true}) {
    DYNAMIC_SECTION("Variable density, pressure-based " << pb) {
      CIncCase c("MUSCL_FLOW= NO");
      CheckIncBoundaryZeroJump(c, pb, 1e-6);
    }
    DYNAMIC_SECTION("Constant density, no energy equation, pressure-based " << pb) {
      CIncCase c("MUSCL_FLOW= NO", CIncCase::CONSTANT_DENSITY);
      CheckIncBoundaryZeroJump(c, pb, 1e-6);
    }
    DYNAMIC_SECTION("Grid motion, pressure-based " << pb) {
      CIncCase c("MUSCL_FLOW= NO\nGRID_MOVEMENT= STEADY_TRANSLATION");
      SetIncGridVelocity(c);
      CheckIncBoundaryZeroJump(c, pb, 1e-6);
    }
  }
}

TEST_CASE("Incompressible viscous flux is exact for a linear flow", "[NumericsSIMD]") {
  const auto linear = CIncCase::Field::LINEAR;
  const std::string lsq = "NUM_METHOD_GRAD= WEIGHTED_LEAST_SQUARES\nMUSCL_FLOW= NO";
  SECTION("Variable density") {
    CIncCase c(lsq, CIncCase::VARIABLE_DENSITY, linear);
    CheckIncLinearViscousFlux<CIncFDSScheme>(c);
  }
  SECTION("Constant density, no energy equation") {
    CIncCase c(lsq, CIncCase::CONSTANT_DENSITY, linear);
    CheckIncLinearViscousFlux<CIncFDSScheme>(c);
  }
}

/*!
 * \brief Compares the SIMD and scalar versions of an incompressible kernel.
 */
template <template <class> class Scheme>
void CompareIncKernels(const std::string& options, bool pb = false) {
  CIncCase c(options);
  auto& config = *c.testCase.config;
  auto& geometry = *c.testCase.geometry;
  auto* solver = c.testCase.solver[FLOW_SOL];

  const auto nEdge = geometry.GetnEdge();
  su2vector<unsigned long> pointI(nEdge), pointJ(nEdge);
  for (auto iEdge = 0ul; iEdge < nEdge; ++iEdge) {
    pointI[iEdge] = geometry.edges->GetNode(iEdge, 0);
    pointJ[iEdge] = geometry.edges->GetNode(iEdge, 1);
  }
  const auto massFluxes = IncPBMassFluxes(c, geometry.edges->GetNormal(), pointI, pointJ, 3, 0.6);

  int iMesh = MESH_0;
  CIncFluxData data;
  if (pb) data.massFluxes = &massFluxes;
  const CNumericsSIMDKernel<Scheme<CIncompressibleViscousFlux<3, Double> > > simd(config, iMesh, data);
  const CNumericsSIMDKernel<Scheme<CIncompressibleViscousFlux<3, su2double> > > scalar(config, iMesh, data);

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
  const passivedouble tol = 1e-13 * maxAbs;
  size_t nDiff = 0;
  for (size_t i = 0; i < valuesSIMD.size(); ++i) nDiff += std::abs(valuesSIMD[i] - valuesScalar[i]) > tol;
  CHECK(nDiff == 0);
}

TEST_CASE("Scalar and SIMD versions of the incompressible flow kernels give the same fluxes", "[NumericsSIMD]") {
  SECTION("FDS") { CompareIncKernels<CIncFDSScheme>("MUSCL_FLOW= YES\nSLOPE_LIMITER_FLOW= VENKATAKRISHNAN"); }
  SECTION("JST") { CompareIncKernels<CIncJSTScheme>("CONV_NUM_METHOD_FLOW= JST"); }
  SECTION("Lax-Friedrichs") { CompareIncKernels<CIncLaxScheme>("CONV_NUM_METHOD_FLOW= LAX-FRIEDRICH"); }
  SECTION("Pressure-based upwind") {
    CompareIncKernels<CIncPBUpwindScheme>("MUSCL_FLOW= YES\nSLOPE_LIMITER_FLOW= VENKATAKRISHNAN", true);
  }
  SECTION("Pressure-based central") { CompareIncKernels<CIncPBCentralScheme>("MUSCL_FLOW= NO", true); }
}
