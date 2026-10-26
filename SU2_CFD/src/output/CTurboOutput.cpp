/*!
 * \file CTurboOutput.cpp
 * \brief Source of the Turbomachinery Performance class
 * \author S. Vitale, N. Anand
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

#include "../../include/output/CTurboOutput.hpp"

CTurbomachineryPrimitiveState::CTurbomachineryPrimitiveState() { density = pressure = tangVelocity = 0.0; }
CTurbomachineryPrimitiveState::CTurbomachineryPrimitiveState(vector<su2double> turboPrimitive, unsigned short nDim,
                                                             su2double tangVel)
    : density(turboPrimitive[0]), pressure(turboPrimitive[1]), tangVelocity(tangVel) {
  velocity = {turboPrimitive.begin() + 2, turboPrimitive.end()};
}

CTurbomachineryCombinedPrimitiveStates::CTurbomachineryCombinedPrimitiveStates(
    const CTurbomachineryPrimitiveState& valInletPrimitiveState,
    const CTurbomachineryPrimitiveState& valOutletPrimitiveState)
    : inletPrimitiveState(valInletPrimitiveState), outletPrimitiveState(valOutletPrimitiveState) {}

CTurbomachineryState::CTurbomachineryState() {
  SetZeroValues();
  area = radius = 0.0;
}

CTurbomachineryState::CTurbomachineryState(unsigned short nDim, su2double valArea, su2double valRadius)
    : CTurbomachineryState() {
  generate_n(back_inserter(velocity), nDim, [] { return 0.0; });
  generate_n(back_inserter(relVelocity), nDim, [] { return 0.0; });
  generate_n(back_inserter(mach), nDim, [] { return 0.0; });
  generate_n(back_inserter(relMach), nDim, [] { return 0.0; });
  area = valArea;
  radius = valRadius;
}

void CTurbomachineryState::ComputeState(CFluidModel& fluidModel, const CTurbomachineryPrimitiveState& primitiveState) {
  /*--- Assign new primitive values ---*/
  density = primitiveState.GetDensity();
  pressure = primitiveState.GetPressure();
  std::vector<su2double> valVelocity = primitiveState.GetVelocity();
  velocity.assign(valVelocity.begin(), valVelocity.end());
  tangVelocity = primitiveState.GetTangVelocity();

  /*--- Compute static TD quantities ---*/
  fluidModel.SetTDStatePrho(pressure, density);
  entropy = fluidModel.GetEntropy();
  enthalpy = fluidModel.GetStaticEnergy() + pressure / density;
  su2double soundSpeed = fluidModel.GetSoundSpeed();

  /*--- Compute total TD quantities ---*/
  totalEnthalpy = enthalpy + 0.5 * GetVelocityValue() * GetVelocityValue();
  fluidModel.SetTDStateHs(totalEnthalpy, entropy);
  totalPressure = fluidModel.GetPressure();
  totalTemperature = fluidModel.GetTemperature();

  /*--- Compute absolute kinematic quantities---*/
  massFlow = density * velocity[0] * area;
  absFlowAngle = atan(velocity[1] / velocity[0]);
  mach.assign(velocity.begin(), velocity.end());
  std::for_each(mach.begin(), mach.end(), [&](su2double& el) { el /= soundSpeed; });

  /*--- Compute relative kinematic quantities ---*/
  su2double tangVel2 = tangVelocity * tangVelocity;
  relVelocity.assign(velocity.begin(), velocity.end());
  relVelocity[1] -= tangVelocity;
  su2double relVel2 = GetRelVelocityValue() * GetRelVelocityValue();
  flowAngle = atan(relVelocity[1] / relVelocity[0]);
  relMach.assign(relVelocity.begin(), relVelocity.end());
  std::for_each(relMach.begin(), relMach.end(), [&](su2double& el) { el /= soundSpeed; });

  /*--- Compute total relative TD quantities ---*/
  rothalpy = enthalpy + 0.5 * relVel2 - 0.5 * tangVel2;
  fluidModel.SetTDStateHs(rothalpy, entropy);
  totalRelPressure = fluidModel.GetPressure();

  /*--- Compute isentropic quantities ---*/
  fluidModel.SetTDStatePs(pressure, entropy);
}

CTurbomachineryBladePerformance::CTurbomachineryBladePerformance(CFluidModel& valFluidModel, unsigned short nDim,
                                                                 su2double areaIn, su2double radiusIn,
                                                                 su2double areaOut, su2double radiusOut)
    : fluidModel(valFluidModel) {
  inletState = CTurbomachineryState(nDim, areaIn, radiusIn);
  outletState = CTurbomachineryState(nDim, areaOut, radiusOut);
}

CTurbineBladePerformance::CTurbineBladePerformance(CFluidModel& valFluidModel, unsigned short nDim, su2double areaIn,
                                                   su2double radiusIn, su2double areaOut, su2double radiusOut)
    : CTurbomachineryBladePerformance(valFluidModel, nDim, areaIn, radiusIn, areaOut, radiusOut) {}

void CTurbineBladePerformance::ComputePerformance(const CTurbomachineryCombinedPrimitiveStates& primitives) {
  /*--- Compute Inlet and Outlet state ---*/
  inletState.ComputeState(fluidModel, primitives.GetInletPrimitiveState());
  outletState.ComputeState(fluidModel, primitives.GetOutletPrimitiveState());

  /*--- Compute isentropic Outflow quantities ---*/
  fluidModel.SetTDStatePs(outletState.GetPressure(), inletState.GetEntropy());
  su2double enthalpyOutIs = fluidModel.GetStaticEnergy() + outletState.GetPressure() / fluidModel.GetDensity();
  su2double tangVel = primitives.GetOutletPrimitiveState().GetTangVelocity();
  su2double relVelOutIs2 = 2 * (outletState.GetRothalpy() - enthalpyOutIs) + tangVel * tangVel;

  /*--- Compute performance ---*/
  entropyGen = (outletState.GetEntropy() - inletState.GetEntropy());
  eulerianWork = inletState.GetTotalEnthalpy() - outletState.GetTotalEnthalpy();
  totalPressureLoss = (inletState.GetTotalRelPressure() - outletState.GetTotalRelPressure()) /
                      (outletState.GetTotalRelPressure() - outletState.GetPressure());
  kineticEnergyLoss = 2 * (outletState.GetEnthalpy() - enthalpyOutIs) / relVelOutIs2;
}

CCompressorBladePerformance::CCompressorBladePerformance(CFluidModel& valFluidModel, unsigned short nDim,
                                                         su2double areaIn, su2double radiusIn, su2double areaOut,
                                                         su2double radiusOut)
    : CTurbomachineryBladePerformance(valFluidModel, nDim, areaIn, radiusIn, areaOut, radiusOut) {}

void CCompressorBladePerformance::ComputePerformance(const CTurbomachineryCombinedPrimitiveStates& primitives) {
  /*--- Compute Inlet and Outlet state ---*/
  inletState.ComputeState(fluidModel, primitives.GetInletPrimitiveState());
  outletState.ComputeState(fluidModel, primitives.GetOutletPrimitiveState());

  /*--- Compute isentropic Outflow quantities ---*/
  fluidModel.SetTDStatePs(outletState.GetPressure(), inletState.GetEntropy());
  su2double enthalpyOutIs = fluidModel.GetStaticEnergy() + outletState.GetPressure() / fluidModel.GetDensity();
  su2double tangVel = primitives.GetOutletPrimitiveState().GetTangVelocity();
  su2double relVelOutIs2 = 2 * (outletState.GetRothalpy() - enthalpyOutIs) + tangVel * tangVel;

  /*--- Compute performance ---*/
  entropyGen = (outletState.GetEntropy() - inletState.GetEntropy());
  eulerianWork = outletState.GetTotalEnthalpy() - inletState.GetTotalEnthalpy();
  totalPressureLoss = (inletState.GetTotalRelPressure() - outletState.GetTotalRelPressure()) /
                      (inletState.GetTotalRelPressure() - inletState.GetPressure());
  kineticEnergyLoss = 2 * (outletState.GetEnthalpy() - enthalpyOutIs) / relVelOutIs2;
}

CPropellorBladePerformance::CPropellorBladePerformance(CFluidModel& valFluidModel, unsigned short nDim,
                                                       su2double areaIn, su2double radiusIn, su2double areaOut,
                                                       su2double radiusOut)
    : CTurbomachineryBladePerformance(valFluidModel, nDim, areaIn, radiusIn, areaOut, radiusOut) {}

void CPropellorBladePerformance::ComputePerformance(const CTurbomachineryCombinedPrimitiveStates& primitives) {
  // TODO: to be implemented
}

CTurboOutput::CTurboOutput(CConfig** config, const CGeometry& geometry, CFluidModel& fluidModel,
                           unsigned short iBladeRow) {
  unsigned short nDim = geometry.GetnDim();

  vector<shared_ptr<CTurbomachineryBladePerformance>> bladeSpanPerformances;
  unsigned short nSpan = config[iBladeRow]->GetnSpanWiseSections();
  for (unsigned short iSpan = 0; iSpan < nSpan + 1; iSpan++) {
    auto areaIn = geometry.GetSpanAreaIn(iBladeRow, iSpan);
    auto areaOut = geometry.GetSpanAreaOut(iBladeRow, iSpan);
    auto radiusIn = geometry.GetTurboRadiusIn(iBladeRow, iSpan);
    auto radiusOut = geometry.GetTurboRadiusOut(iBladeRow, iSpan);

    /* Switch between the Turbomachinery Performance Kind */
    switch (config[ZONE_0]->GetKindTurboPerf(iBladeRow)) {
      case TurboPerfKind::TURBINE:
        bladeSpanPerformances.push_back(
            make_shared<CTurbineBladePerformance>(fluidModel, nDim, areaIn, radiusIn, areaOut, radiusOut));
        break;

      case TurboPerfKind::COMPRESSOR:
        bladeSpanPerformances.push_back(
            make_shared<CCompressorBladePerformance>(fluidModel, nDim, areaIn, radiusIn, areaOut, radiusOut));
        break;

      case TurboPerfKind::PROPELLOR:
        bladeSpanPerformances.push_back(
            make_shared<CPropellorBladePerformance>(fluidModel, nDim, areaIn, radiusIn, areaOut, radiusOut));
        break;

      default:
        bladeSpanPerformances.push_back(
            make_shared<CTurbineBladePerformance>(fluidModel, nDim, areaIn, radiusIn, areaOut, radiusOut));
        break;
    }
  }
  bladesPerformances = bladeSpanPerformances;
}

void CTurboOutput::ComputeTurbomachineryPerformance(
    vector<CTurbomachineryCombinedPrimitiveStates> const bladePrimitives, unsigned short iBladeRow) {
  ComputePerBlade(bladesPerformances, bladePrimitives);
}

void CTurboOutput::ComputePerBlade(vector<shared_ptr<CTurbomachineryBladePerformance>> const bladePerformances,
                                   vector<CTurbomachineryCombinedPrimitiveStates> const bladePrimitives) {
  for (unsigned i = 0; i < bladePerformances.size(); ++i) {
    ComputePerSpan(bladePerformances[i], bladePrimitives[i]);
  }
}

void CTurboOutput::ComputePerSpan(shared_ptr<CTurbomachineryBladePerformance> const spanPerformances,
                                  const CTurbomachineryCombinedPrimitiveStates& spanPrimitives) {
  spanPerformances->ComputePerformance(spanPrimitives);
}

bool CTurboOutput::IsTurboObjective(unsigned short kind) {
  return kind == ENTROPY_GENERATION || kind == TOTAL_PRESSURE_LOSS || kind == KINETIC_ENERGY_LOSS;
}

su2double CTurboOutput::GetObjectiveValue(unsigned short kind) const {
  /*--- Use the tip-span (last element) performance, consistent with how ComputeTurboBladePerformance
   *    selects the representative blade performance for objective function evaluation. ---*/
  const auto& perf = bladesPerformances.back();
  switch (kind) {
    case ENTROPY_GENERATION:
      return perf->GetEntropyGen();
    case TOTAL_PRESSURE_LOSS:
      return perf->GetTotalPressureLoss();
    case KINETIC_ENERGY_LOSS:
      return perf->GetKineticEnergyLoss();
    default:
      return 0.0;
  }
}

CTurbomachineryStagePerformance::CTurbomachineryStagePerformance(CFluidModel& fluid) : fluidModel(fluid) {}

void CTurbomachineryStagePerformance::ComputePerformanceStage(const CTurbomachineryState& inState,
                                                              const CTurbomachineryState& outState,
                                                              const CConfig* config) {
  switch (config->GetKindTurboPerf(ZONE_0)) {
    case TurboPerfKind::TURBINE:
      ComputeTurbineStagePerformance(inState, outState);
      break;

    case TurboPerfKind::COMPRESSOR:
      ComputeCompressorStagePerformance(inState, outState);
      break;

    default:
      ComputeTurbineStagePerformance(inState, outState);
      break;
  }
}

void CTurbomachineryStagePerformance::ComputeTurbineStagePerformance(const CTurbomachineryState& inState,
                                                                     const CTurbomachineryState& outState) {
  /*--- Compute isentropic Outflow quantities ---*/
  fluidModel.SetTDStatePs(outState.GetPressure(), inState.GetEntropy());
  su2double enthalpyOutIs = fluidModel.GetStaticEnergy() + outState.GetPressure() / fluidModel.GetDensity();
  su2double totEnthalpyOutIs = enthalpyOutIs + 0.5 * outState.GetVelocityValue() * outState.GetVelocityValue();
  su2double tangVel = outState.GetTangVelocity();
  su2double relVelOutIs2 = 2 * (outState.GetRothalpy() - enthalpyOutIs) + tangVel * tangVel;

  /*--- Compute turbine stage performance ---*/
  normEntropyGen = (outState.GetEntropy() - inState.GetEntropy()) / inState.GetEntropy();
  eulerianWork = inState.GetTotalEnthalpy() - outState.GetTotalEnthalpy();
  totalStaticEfficiency = eulerianWork / (inState.GetTotalEnthalpy() - enthalpyOutIs);
  totalTotalEfficiency = eulerianWork / (inState.GetTotalEnthalpy() - totEnthalpyOutIs);
  totalStaticPressureRatio = inState.GetTotalPressure() / outState.GetPressure();
  totalTotalPressureRatio = inState.GetTotalPressure() / outState.GetTotalPressure();
  totalPressureLoss = (inState.GetTotalRelPressure() - outState.GetTotalRelPressure()) /
                      (outState.GetTotalRelPressure() - outState.GetPressure());
  kineticEnergyLoss = 2 * (outState.GetEnthalpy() - enthalpyOutIs) / relVelOutIs2;
}

void CTurbomachineryStagePerformance::ComputeCompressorStagePerformance(const CTurbomachineryState& inState,
                                                                        const CTurbomachineryState& outState) {
  /*--- Compute isentropic Outflow quantities ---*/
  fluidModel.SetTDStatePs(outState.GetPressure(), inState.GetEntropy());
  su2double enthalpyOutIs = fluidModel.GetStaticEnergy() + outState.GetPressure() / fluidModel.GetDensity();
  su2double totEnthalpyOutIs = enthalpyOutIs + 0.5 * outState.GetVelocityValue() * outState.GetVelocityValue();
  su2double tangVel = outState.GetTangVelocity();
  su2double relVelOutIs2 = 2 * (outState.GetRothalpy() - enthalpyOutIs) + tangVel * tangVel;

  /*--- Compute compressor stage performance ---*/
  normEntropyGen = (outState.GetEntropy() - inState.GetEntropy()) / inState.GetEntropy();
  eulerianWork = outState.GetTotalEnthalpy() - inState.GetTotalEnthalpy();
  totalStaticEfficiency = (enthalpyOutIs - inState.GetTotalEnthalpy()) / eulerianWork;
  totalTotalEfficiency = (totEnthalpyOutIs - inState.GetTotalEnthalpy()) / eulerianWork;
  totalStaticPressureRatio = outState.GetPressure() / inState.GetTotalPressure();
  totalTotalPressureRatio = outState.GetTotalPressure() / inState.GetTotalPressure();
  totalPressureLoss = (inState.GetTotalRelPressure() - outState.GetTotalRelPressure()) /
                      (inState.GetTotalRelPressure() - inState.GetPressure());
  kineticEnergyLoss = 2 * (outState.GetEnthalpy() - enthalpyOutIs) / relVelOutIs2;
}
