/*!
 * \file CNumerics_tests.cpp
 * \brief Unit tests for the numerics classes.
 * \author C. Pederson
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
#include <array>
#include <cmath>
#include <sstream>
#include <vector>
#include "../../../SU2_CFD/include/numerics/CNumerics.hpp"
#include "../../../SU2_CFD/include/numerics/NEMO/NEMO_diffusion.hpp"

TEST_CASE("NTS blending has a minimum of 0.05", "[Upwind/central blending]") {
  std::stringstream configOptions;

  configOptions << "SOLVER= NAVIER_STOKES" << std::endl;
  configOptions << "ROE_LOW_DISSIPATION= "
                << "NTS" << std::endl;
  configOptions << "REYNOLDS_NUMBER= 5" << std::endl;

  /*--- Setup ---*/

  CConfig* config = new CConfig(configOptions, Su2Component::SU2_CFD, false);

  const su2double dissipationI = 0;
  const su2double dissipationJ = 0;
  const su2double sensorI = 0;
  const su2double sensorJ = 0;

  /*--- Test ---*/

  CNumerics numerics;
  const su2double dissipationIj = numerics.GetRoeDissipation(dissipationI, dissipationJ, sensorI, sensorJ, config);

  REQUIRE(dissipationIj >= 0.05);

  /*--- Teardown ---*/

  delete config;
}

TEST_CASE("QCR2000 corrects only the turbulent stress", "[QCR]") {
  constexpr size_t nDim = 3;
  su2double gradvel[3][3] = {{0.0}};
  gradvel[0][1] = 100.0;
  const su2double muLam = 2.0;
  const su2double muTurb = 3.0;

  /*--- At a no-slip wall the eddy viscosity is zero, so the correction
   * must leave the (purely laminar) stress tensor unchanged. ---*/

  su2double tauWall[3][3] = {{0.0}}, tauWallRef[3][3] = {{0.0}};
  CNumerics::ComputeStressTensor(nDim, tauWall, gradvel, muLam);
  CNumerics::ComputeStressTensor(nDim, tauWallRef, gradvel, muLam);
  CNumerics::AddQCR(nDim, gradvel, tauWall, 0.0);
  for (size_t iDim = 0; iDim < nDim; iDim++)
    for (size_t jDim = 0; jDim < nDim; jDim++) REQUIRE(tauWall[iDim][jDim] == tauWallRef[iDim][jDim]);

  /*--- Scaling the correction of the total stress by mu_t / (mu_l + mu_t)
   * is equivalent to correcting the turbulent stress tensor alone. ---*/

  su2double tauTotal[3][3] = {{0.0}}, tauTurb[3][3] = {{0.0}}, tauLam[3][3] = {{0.0}};
  CNumerics::ComputeStressTensor(nDim, tauTotal, gradvel, muLam + muTurb);
  CNumerics::ComputeStressTensor(nDim, tauTurb, gradvel, muTurb);
  CNumerics::ComputeStressTensor(nDim, tauLam, gradvel, muLam);
  CNumerics::AddQCR(nDim, gradvel, tauTotal, muTurb / (muLam + muTurb));
  CNumerics::AddQCR(nDim, gradvel, tauTurb, 1.0);
  for (size_t iDim = 0; iDim < nDim; iDim++)
    for (size_t jDim = 0; jDim < nDim; jDim++)
      REQUIRE(tauTotal[iDim][jDim] == Approx(tauLam[iDim][jDim] + tauTurb[iDim][jDim]).margin(1e-12));
}

namespace {

struct NEMOViscousFixture {
  static constexpr unsigned short N_DIM = 2;
  static constexpr unsigned short N_SPECIES = 5;
  static constexpr unsigned short N_VAR = N_SPECIES + N_DIM + 2;
  static constexpr unsigned short N_PRIM_VAR = N_SPECIES + N_DIM + 10;
  static constexpr unsigned short N_PRIM_VAR_GRAD = N_SPECIES + N_DIM + 8;
  static constexpr unsigned short T_INDEX = N_SPECIES;
  static constexpr unsigned short TVE_INDEX = N_SPECIES + 1;
  static constexpr unsigned short VEL_INDEX = N_SPECIES + 2;
  static constexpr unsigned short P_INDEX = N_SPECIES + N_DIM + 2;
  static constexpr unsigned short RHO_INDEX = N_SPECIES + N_DIM + 3;
  static constexpr unsigned short H_INDEX = N_SPECIES + N_DIM + 4;
  static constexpr unsigned short A_INDEX = N_SPECIES + N_DIM + 5;
  static constexpr unsigned short RHOCVTR_INDEX = N_SPECIES + N_DIM + 6;
  static constexpr unsigned short RHOCVVE_INDEX = N_SPECIES + N_DIM + 7;

  std::stringstream options;
  CConfig* config = nullptr;
  std::vector<su2double> primitiveI = std::vector<su2double>(N_PRIM_VAR, 0.0);
  std::vector<su2double> primitiveJ = std::vector<su2double>(N_PRIM_VAR, 0.0);
  su2activematrix gradientI = su2activematrix(N_PRIM_VAR_GRAD, N_DIM);
  su2activematrix gradientJ = su2activematrix(N_PRIM_VAR_GRAD, N_DIM);
  std::array<su2double, N_SPECIES> diffusionI{};
  std::array<su2double, N_SPECIES> diffusionJ{};
  std::array<su2double, N_SPECIES> eveI{};
  std::array<su2double, N_SPECIES> eveJ{};
  std::array<su2double, N_SPECIES> cvveI{};
  std::array<su2double, N_SPECIES> cvveJ{};
  std::array<su2double, N_VAR> dTI{};
  std::array<su2double, N_VAR> dTJ{};
  std::array<su2double, N_VAR> dTveI{};
  std::array<su2double, N_VAR> dTveJ{};
  const std::array<su2double, N_DIM> coordI{0.0, 0.0};
  const std::array<su2double, N_DIM> coordJ{3.0, 4.0};
  const std::array<su2double, N_DIM> normal{0.6, 0.8};

  NEMOViscousFixture() {
    options << "SOLVER= NEMO_NAVIER_STOKES\n"
            << "GAS_MODEL= AIR-5\n"
            << "GAS_COMPOSITION= (0.77, 0.23, 0.0, 0.0, 0.0)\n"
            << "FLUID_MODEL= SU2_NONEQ\n"
            << "FROZEN_MIXTURE= YES\n"
            << "TIME_DISCRE_FLOW= EULER_IMPLICIT\n"
            << "CONV_NUM_METHOD_FLOW= AUSM\n";
    config = new CConfig(options, Su2Component::SU2_CFD, false);

    primitiveI[0] = primitiveJ[0] = 0.77;
    primitiveI[1] = primitiveJ[1] = 0.23;
    primitiveI[T_INDEX] = primitiveJ[T_INDEX] = 300.0;
    primitiveI[TVE_INDEX] = primitiveJ[TVE_INDEX] = 300.0;
    primitiveI[P_INDEX] = primitiveJ[P_INDEX] = 101325.0;
    primitiveI[RHO_INDEX] = primitiveJ[RHO_INDEX] = 1.0;
    primitiveI[H_INDEX] = primitiveJ[H_INDEX] = 3.0e5;
    primitiveI[A_INDEX] = primitiveJ[A_INDEX] = 340.0;
    primitiveI[RHOCVTR_INDEX] = primitiveJ[RHOCVTR_INDEX] = 700.0;
    primitiveI[RHOCVVE_INDEX] = primitiveJ[RHOCVVE_INDEX] = 1.0;
    gradientI = su2double(0.0);
    gradientJ = su2double(0.0);
  }

  ~NEMOViscousFixture() { delete config; }

  void SetCommon(CNumerics& numerics) {
    numerics.SetCoord(coordI.data(), coordJ.data());
    numerics.SetNormal(normal.data());
    numerics.SetPrimitive(primitiveI.data(), primitiveJ.data());
    numerics.SetPrimVarGradient(CMatrixView<const su2double>(gradientI), CMatrixView<const su2double>(gradientJ));
    numerics.SetDiffusionCoeff(diffusionI.data(), diffusionJ.data());
    numerics.SetLaminarViscosity(2.0, 2.0);
    numerics.SetEddyViscosity(0.0, 0.0);
    numerics.SetThermalConductivity(0.0, 0.0);
    numerics.SetThermalConductivityVe(0.0, 0.0);
    numerics.SetEve(eveI.data(), eveJ.data());
    numerics.SetCvve(cvveI.data(), cvveJ.data());
    numerics.SetdTdU(dTI.data(), dTJ.data());
    numerics.SetdTvedU(dTveI.data(), dTveJ.data());
  }

  template <class Numerics>
  su2double DirectionalFlux(Numerics& numerics) {
    SetCommon(numerics);
    const auto residual = numerics.ComputeResidual(config);
    su2double projected = 0.0;
    for (unsigned short component = 0; component < N_DIM; ++component)
      projected += normal[component] * residual.residual[N_SPECIES + component];
    return projected;
  }

  static su2double DirectionalJacobian(const su2double* const* matrix, const std::array<su2double, N_DIM>& direction) {
    su2double value = 0.0;
    for (unsigned short row = 0; row < N_DIM; ++row)
      for (unsigned short column = 0; column < N_DIM; ++column)
        value += direction[row] * matrix[N_SPECIES + row][N_SPECIES + column] * direction[column];
    return value;
  }
};

}  // namespace

TEST_CASE("NEMO corrected viscous residual returns distinct i and j Jacobians", "[NEMO][viscous][Jacobian]") {
  NEMOViscousFixture fixture;
  CAvgGradCorrectedNEMO numerics(fixture.N_DIM, fixture.N_VAR, fixture.N_PRIM_VAR, fixture.N_PRIM_VAR_GRAD,
                                 fixture.config);
  fixture.SetCommon(numerics);
  const auto base = numerics.ComputeResidual(fixture.config);
  /*--- Copy these values: later residual evaluations reuse the numerics'
   * Jacobian storage. ---*/
  const su2double analyticI = fixture.DirectionalJacobian(base.jacobianI, fixture.normal);
  const su2double analyticJ = fixture.DirectionalJacobian(base.jacobianJ, fixture.normal);

  /*--- Independent Newtonian-stress result for this longitudinal mode:
   * tau_nn = (4/3) mu du_n/dn. The unit face normal is parallel to the
   * length-5 edge, with mu = 2 and rho = 1, hence the momentum derivatives
   * are -(4/3) mu/(rho d) = -8/15 at i and +8/15 at j. ---*/
  REQUIRE(analyticI == Approx(-8.0 / 15.0).epsilon(1.0e-12));
  REQUIRE(analyticJ == Approx(8.0 / 15.0).epsilon(1.0e-12));
  REQUIRE(analyticI != Approx(analyticJ));

  /*--- Differentiate only the returned momentum flux, without using its
   * Jacobians to construct the reference. Perturb each endpoint's momentum
   * along the normal; density, thermodynamic inputs, transport and supplied
   * zero gradients stay fixed. The corrected numerics reconstructs the
   * edge gradient itself. This tests the controlled momentum mode, not the
   * full thermochemical derivative of the approximate viscous Jacobian. ---*/
  for (unsigned short endpoint = 0; endpoint < 2; ++endpoint) {
    auto& primitive = endpoint == 0 ? fixture.primitiveI : fixture.primitiveJ;
    const auto original = primitive;
    for (const auto step : {1.0e-4, 1.0e-6}) {
      INFO("endpoint = " << endpoint << ", momentum step = " << step);
      for (unsigned short component = 0; component < fixture.N_DIM; ++component)
        primitive[fixture.VEL_INDEX + component] =
            original[fixture.VEL_INDEX + component] + step * fixture.normal[component] / original[fixture.RHO_INDEX];
      const su2double fluxPlus = fixture.DirectionalFlux(numerics);

      for (unsigned short component = 0; component < fixture.N_DIM; ++component)
        primitive[fixture.VEL_INDEX + component] =
            original[fixture.VEL_INDEX + component] - step * fixture.normal[component] / original[fixture.RHO_INDEX];
      const su2double fluxMinus = fixture.DirectionalFlux(numerics);
      primitive = original;

      REQUIRE(std::isfinite(SU2_TYPE::GetValue(fluxPlus)));
      REQUIRE(std::isfinite(SU2_TYPE::GetValue(fluxMinus)));
      const su2double finiteDifference = (fluxPlus - fluxMinus) / (2.0 * step);
      const su2double analytic = endpoint == 0 ? analyticI : analyticJ;
      CHECK(finiteDifference == Approx(analytic).epsilon(1.0e-8).margin(1.0e-10));
    }
  }
}
