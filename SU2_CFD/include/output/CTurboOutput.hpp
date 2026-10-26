/*!
 * \file CTurboOutput.hpp
 * \brief Headers of the Turbomachinery Performance class.
 * \author S. Vitale, N. Anand
 * \version 7.5.1 "Blackbird"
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

#include <vector>
#include <memory>
#include <algorithm>
#include <iterator>
#include <numeric>
#include "../../../Common/include/geometry/CGeometry.hpp"
#include "../../../Common/include/CConfig.hpp"
#include "../fluid/CFluidModel.hpp"

/*!
 * \brief Class containing the required primitive variables for initiating a turboperformance calculation
 * \author S. Vitale, N. Anand, J. Kelly
 * \ingroup Output
 */
class CTurbomachineryPrimitiveState {
 private:
  su2double density, pressure, tangVelocity;
  vector<su2double> velocity;

 public:
  CTurbomachineryPrimitiveState();

  CTurbomachineryPrimitiveState(vector<su2double> turboPrimitives, unsigned short nDim, su2double tangVel);

  const su2double& GetDensity() const { return density; }

  const su2double& GetPressure() const { return pressure; }

  const su2double& GetTangVelocity() const { return tangVelocity; }

  const std::vector<su2double>& GetVelocity() const { return velocity; }
};

/*!
 * \brief Class containing the combined primitive inlet and outlet states for a given blade
 * \author S. Vitale, N. Anand, J. Kelly
 * \ingroup Output
 */
class CTurbomachineryCombinedPrimitiveStates {
 private:
  CTurbomachineryPrimitiveState inletPrimitiveState;
  CTurbomachineryPrimitiveState outletPrimitiveState;

 public:
  CTurbomachineryCombinedPrimitiveStates(const CTurbomachineryPrimitiveState& inletPrimitiveState,
                                         const CTurbomachineryPrimitiveState& outletPrimitiveState);

  const CTurbomachineryPrimitiveState& GetInletPrimitiveState() const& { return inletPrimitiveState; }

  const CTurbomachineryPrimitiveState& GetOutletPrimitiveState() const& { return outletPrimitiveState; }
};

/*!
 * \brief Class containing state information for a turbomachine
 * \author S. Vitale, N. Anand, J. Kelly
 * \ingroup Output
 */
class CTurbomachineryState {
 private:
  su2double density, pressure, entropy, enthalpy, temperature, totalTemperature, totalPressure, totalEnthalpy;
  su2double absFlowAngle, flowAngle, massFlow, rothalpy, tangVelocity, totalRelPressure;
  vector<su2double> velocity, relVelocity, mach, relMach;
  su2double area, radius;

 public:
  CTurbomachineryState();

  CTurbomachineryState(unsigned short nDim, su2double area, su2double radius);

  inline void SetZeroValues() {
    density = pressure = entropy = enthalpy = temperature = totalTemperature = totalPressure = totalEnthalpy = 0.0;
    absFlowAngle = flowAngle = massFlow = rothalpy = totalRelPressure = 0.0;
  }

  void ComputeState(CFluidModel& fluidModel, const CTurbomachineryPrimitiveState& primitiveState);

  const su2double& GetDensity() const { return density; }

  const su2double& GetPressure() const { return pressure; }

  const su2double& GetEntropy() const { return entropy; }

  const su2double& GetEnthalpy() const { return enthalpy; }

  const su2double& GetTemperature() const { return temperature; }

  const su2double& GetTotalTemperature() const { return totalTemperature; }

  const su2double& GetTotalPressure() const { return totalPressure; }

  const su2double& GetTotalRelPressure() const { return totalRelPressure; }

  const su2double& GetTotalEnthalpy() const { return totalEnthalpy; }

  const su2double& GetAbsFlowAngle() const { return absFlowAngle; }

  const su2double& GetFlowAngle() const { return flowAngle; }

  const su2double& GetMassFlow() const { return massFlow; }

  const su2double& GetRothalpy() const { return rothalpy; }

  const su2double& GetTangVelocity() const { return tangVelocity; }

  const vector<su2double>& GetVelocity() const { return velocity; }

  const vector<su2double>& GetMach() const { return mach; }

  su2double GetVelocityValue() const { return Norm(velocity); }

  su2double GetMachValue() const { return Norm(mach); }

  su2double GetRelVelocityValue() const { return Norm(relVelocity); }

  su2double GetRelMachValue() const { return Norm(relMach); }

  su2double Norm(const vector<su2double>& u) const {
    su2double accum = 0.;
    for (auto i = 0u; i < u.size(); ++i) {
      accum += u[i] * u[i];
    }
    return sqrt(accum);
  }
};

/*!
 * \brief Class containing additional states and performance calculation routines for blades in different turbomachines
 * \author S. Vitale, N. Anand, J. Kelly
 * \ingroup Output
 */
class CTurbomachineryBladePerformance {
 protected:
  CTurbomachineryState inletState;
  CTurbomachineryState outletState;
  su2double kineticEnergyLoss, totalPressureLoss, entropyGen, pressureRatio, eulerianWork;
  CFluidModel& fluidModel;

 public:
  CTurbomachineryBladePerformance(CFluidModel& fluidModel, unsigned short nDim, su2double areaIn, su2double radiusIn,
                                  su2double areaOut, su2double radiusOut);

  virtual ~CTurbomachineryBladePerformance() = default;

  virtual void ComputePerformance(const CTurbomachineryCombinedPrimitiveStates& primitives){};

  const CTurbomachineryState& GetInletState() { return inletState; }

  const CTurbomachineryState& GetOutletState() { return outletState; }

  const su2double& GetKineticEnergyLoss() const { return kineticEnergyLoss; }

  const su2double& GetTotalPressureLoss() const { return totalPressureLoss; }

  const su2double& GetEntropyGen() const { return entropyGen; }

  const su2double& GetPressureRatio() const { return pressureRatio; }

  const su2double& GetEulerianWork() const { return eulerianWork; }
};

class CTurbineBladePerformance : public CTurbomachineryBladePerformance {
 public:
  CTurbineBladePerformance(CFluidModel& fluidModel, unsigned short nDim, su2double areaIn, su2double radiusIn,
                           su2double areaOut, su2double radiusOut);

  void ComputePerformance(const CTurbomachineryCombinedPrimitiveStates& primitives) override;
};

class CCompressorBladePerformance : public CTurbomachineryBladePerformance {
 public:
  CCompressorBladePerformance(CFluidModel& fluidModel, unsigned short nDim, su2double areaIn, su2double radiusIn,
                              su2double areaOut, su2double radiusOut);

  void ComputePerformance(const CTurbomachineryCombinedPrimitiveStates& primitives) override;
};

class CPropellorBladePerformance : public CTurbomachineryBladePerformance {
 public:
  CPropellorBladePerformance(CFluidModel& fluidModel, unsigned short nDim, su2double areaIn, su2double radiusIn,
                             su2double areaOut, su2double radiusOut);

  void ComputePerformance(const CTurbomachineryCombinedPrimitiveStates& primitives) override;
};

/*!
 * \brief Class for computng full stage performance
 * \author S. Vitale, N. Anand, J. Kelly
 * \ingroup Output
 */
class CTurbomachineryStagePerformance {
 protected:
  su2double totalStaticEfficiency, totalTotalEfficiency, normEntropyGen, totalStaticPressureRatio,
      totalTotalPressureRatio, eulerianWork, totalPressureLoss, kineticEnergyLoss;
  CFluidModel& fluidModel;

 public:
  CTurbomachineryStagePerformance(CFluidModel& fluid);

  virtual ~CTurbomachineryStagePerformance() = default;

  virtual void ComputePerformanceStage(const CTurbomachineryState& inState, const CTurbomachineryState& outState,
                                       const CConfig* config);

  virtual void ComputeTurbineStagePerformance(const CTurbomachineryState& inState,
                                              const CTurbomachineryState& outState);

  virtual void ComputeCompressorStagePerformance(const CTurbomachineryState& inState,
                                                 const CTurbomachineryState& outState);

  su2double GetTotalStaticEfficiency() const { return totalStaticEfficiency; }

  su2double GetTotalTotalEfficiency() const { return totalTotalEfficiency; }

  su2double GetEulerianWork() const { return eulerianWork; }

  su2double GetNormEntropyGen() const { return normEntropyGen; }

  su2double GetTotalStaticPressureRatio() const { return totalStaticPressureRatio; }

  su2double GetTotalTotalPressureRatio() const { return totalTotalPressureRatio; }

  su2double GetTotalPressureLoss() const { return totalPressureLoss; }

  su2double GetKineticEnergyLoss() const { return kineticEnergyLoss; }
};

/*!
 * \brief Class for handling the calculation of turboperformance variables across a blade, span and full machine
 * \author S. Vitale, N. Anand, J. Kelly
 * \ingroup Output
 */
class CTurboOutput {
 private:
  vector<shared_ptr<CTurbomachineryBladePerformance>> bladesPerformances;

  static void ComputePerBlade(vector<shared_ptr<CTurbomachineryBladePerformance>> const bladePerformances,
                              vector<CTurbomachineryCombinedPrimitiveStates> const bladePrimitives);

  static void ComputePerSpan(shared_ptr<CTurbomachineryBladePerformance> const spanPerformances,
                             const CTurbomachineryCombinedPrimitiveStates& spanPrimitives);

 public:
  CTurboOutput(CConfig** config, const CGeometry& geometry, CFluidModel& fluidModel, unsigned short iBladeRow);

  const vector<shared_ptr<CTurbomachineryBladePerformance>>& GetBladesPerformances() const {
    return bladesPerformances;
  }

  void ComputeTurbomachineryPerformance(vector<CTurbomachineryCombinedPrimitiveStates> const primitives,
                                        unsigned short iBladeRow);

  /*!
   * \brief Returns true if the given objective function kind is a turbomachinery objective
   *        that can be evaluated via GetObjectiveValue.
   * \param[in] kind - Objective function kind (ENUM_OBJECTIVE value).
   */
  static bool IsTurboObjective(unsigned short kind);

  /*!
   * \brief Get the value of a turbomachinery objective function from the tip span performance.
   * \param[in] kind - Objective function kind (ENUM_OBJECTIVE value).
   * \return The objective function value, or 0.0 for unrecognised kinds.
   */
  su2double GetObjectiveValue(unsigned short kind) const;
};
