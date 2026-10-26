/*!
 * \file CConjugateHeatInterface.cpp
 * \brief Declaration and inlines of the class to transfer temperature and heatflux
 *        density for conjugate heat interfaces between structure and fluid zones.
 * \author O. Burghardt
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

#include "../../../include/interfaces/cht/CConjugateHeatInterface.hpp"
#include "../../../../Common/include/CConfig.hpp"
#include "../../../../Common/include/geometry/CGeometry.hpp"
#include "../../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../../include/solvers/CSolver.hpp"

CConjugateHeatInterface::CConjugateHeatInterface(unsigned short valNVar, unsigned short nConst) :
  CInterface(valNVar, nConst) {
}

void CConjugateHeatInterface::GetDonorVariable(CSolver *donorSolution, CGeometry *donorGeometry,
                                                const CConfig *donorConfig, unsigned long markerDonor,
                                                unsigned long vertexDonor, unsigned long pointDonor) {

  /*--- Compute distance of donor point to pointNormal for T-gradient/heatflux computation ---*/
  const auto nDim = donorGeometry->GetnDim();
  const auto coord = donorGeometry->nodes->GetCoord(pointDonor);
  const auto pointNormal = donorGeometry->vertex[markerDonor][vertexDonor]->GetNormalNeighbor();
  const auto coordNormal = donorGeometry->nodes->GetCoord(pointNormal);

  su2double edgeVector[MAXNDIM] = {0.0};
  GeometryToolbox::Distance(nDim, coordNormal, coord, edgeVector);
  const su2double dist = GeometryToolbox::Norm(nDim, edgeVector);

  /*--- Retrieve temperature solution and its gradient ---*/

  const su2double twall   = donorSolution->GetNodes()->GetTemperature(pointDonor);
  const su2double tnormal = donorSolution->GetNodes()->GetTemperature(pointNormal);

  const su2double dTdn = (twall - tnormal)/dist;
  // TODO: Check if these improve accuracy, if needed at all
  //    const auto Normal = donorGeometry->vertex[markerDonor][vertexDonor]->GetNormal();
  //    su2double Area = GeometryToolbox::Norm(nDim, Normal);
  //    for (iDim = 0; iDim < nDim; iDim++) {
  //      dTdn += (twall - tnormal)/dist * (edgeVector[iDim]/dist) * (Normal[iDim]/Area);
  //    }

  /*--- Calculate the heat flux density (temperature gradient times thermal conductivity) and
        thermal conductivity divided by distance. ---*/
  su2double thermalConductivity = 0.0;
  su2double heatFluxDensity = 0.0;
  su2double conductivityOverDist = 0.0;

  const bool compressibleFlow = (donorConfig->GetKindRegime() == EnumRegime::COMPRESSIBLE);
  const bool incompressibleFlow = (donorConfig->GetKindRegime() == EnumRegime::INCOMPRESSIBLE) &&
                                   (donorConfig->GetEnergyEquation() || (donorConfig->GetKindFluidModel() == EnumFluidmodel::FLUID_FLAMELET));

  if (compressibleFlow) {

    const su2double thermalConductivityND = donorSolution->GetNodes()->GetThermalConductivity(pointDonor);
    heatFluxDensity = thermalConductivityND*dTdn;

    if ((donorConfig->GetKindCHTCoupling() == ChtCoupling::DIRECT_TEMPERATURE_ROBIN_HEATFLUX) ||
        (donorConfig->GetKindCHTCoupling() == ChtCoupling::AVERAGED_TEMPERATURE_ROBIN_HEATFLUX)) {

      thermalConductivity   = thermalConductivityND*donorConfig->GetViscosityRef();
      conductivityOverDist = thermalConductivity/dist;
    }
  }
  else if (incompressibleFlow) {

    const auto iPoint = donorGeometry->vertex[markerDonor][vertexDonor]->GetNode();

    const su2double thermalConductivityND  = donorSolution->GetNodes()->GetThermalConductivity(iPoint);
    heatFluxDensity       = thermalConductivityND*dTdn;

    if ((donorConfig->GetKindCHTCoupling() == ChtCoupling::DIRECT_TEMPERATURE_ROBIN_HEATFLUX) ||
        (donorConfig->GetKindCHTCoupling() == ChtCoupling::AVERAGED_TEMPERATURE_ROBIN_HEATFLUX)) {

      switch (donorConfig->GetKindConductivityModel()) {

        case CONDUCTIVITYMODEL::CONSTANT:
        case CONDUCTIVITYMODEL::FLAMELET:
        case CONDUCTIVITYMODEL::CANTERA:
        case CONDUCTIVITYMODEL::COOLPROP:
          thermalConductivity = thermalConductivityND*donorConfig->GetThermalConductivityRef();
          break;
        case CONDUCTIVITYMODEL::CONSTANT_PRANDTL:
          thermalConductivity = thermalConductivityND*donorConfig->GetGasConstantRef()
                                 *donorConfig->GetViscosityRef();
          break;
        case CONDUCTIVITYMODEL::POLYNOMIAL:
          SU2_MPI::Error("Polynomial Conductivity model not implemented for CHT interface.", CURRENT_FUNCTION);
          break;
      }

      conductivityOverDist  = thermalConductivity/dist;
    }
  }
  else if (donorConfig->GetHeatProblem()) {

    /*--- Heat solver stand-alone case ---*/

    const su2double thermalDiffusivity = donorConfig->GetThermalDiffusivity();
    heatFluxDensity = thermalDiffusivity*dTdn;


    if ((donorConfig->GetKindCHTCoupling() == ChtCoupling::DIRECT_TEMPERATURE_ROBIN_HEATFLUX) ||
        (donorConfig->GetKindCHTCoupling() == ChtCoupling::AVERAGED_TEMPERATURE_ROBIN_HEATFLUX)) {

      /*--- Apply contact resistance to solid-to-solid heat transfer boundary ---*/
      const su2double rhoCpSolid = donorConfig->GetSpecificHeatCp()*donorConfig->GetMaterialDensity(0);
      thermalConductivity = thermalDiffusivity * rhoCpSolid;
      conductivityOverDist  = thermalConductivity/(dist + thermalConductivity * contactResistance);
    }
  }

  /*--- Set the conjugate heat variables that are transferred by default ---*/

  donorVariable[0] = twall*donorConfig->GetTemperatureRef();
  donorVariable[1] = heatFluxDensity*donorConfig->GetHeatFluxRef();

  /*--- We only need these for the Robin BC option ---*/

  if ((donorConfig->GetKindCHTCoupling() == ChtCoupling::DIRECT_TEMPERATURE_ROBIN_HEATFLUX) ||
      (donorConfig->GetKindCHTCoupling() == ChtCoupling::AVERAGED_TEMPERATURE_ROBIN_HEATFLUX)) {

    donorVariable[2] = conductivityOverDist;
    donorVariable[3] = tnormal*donorConfig->GetTemperatureRef();
  }

}

void CConjugateHeatInterface::SetTargetVariable(CSolver *targetSolution, CGeometry *targetGeometry,
                                                 const CConfig *targetConfig, unsigned long markerTarget,
                                                 unsigned long vertexTarget, unsigned long pointTarget) {

  targetSolution->SetConjugateHeatVariable(markerTarget, vertexTarget, 0,
                                            targetConfig->GetRelaxationFactorCHT(), targetVariable[0]);
  targetSolution->SetConjugateHeatVariable(markerTarget, vertexTarget, 1,
                                            targetConfig->GetRelaxationFactorCHT(), targetVariable[1]);

  if ((targetConfig->GetKindCHTCoupling() == ChtCoupling::DIRECT_TEMPERATURE_ROBIN_HEATFLUX) ||
      (targetConfig->GetKindCHTCoupling() == ChtCoupling::AVERAGED_TEMPERATURE_ROBIN_HEATFLUX)) {

    targetSolution->SetConjugateHeatVariable(markerTarget, vertexTarget, 2,
                                              targetConfig->GetRelaxationFactorCHT(), targetVariable[2]);
    targetSolution->SetConjugateHeatVariable(markerTarget, vertexTarget, 3,
                                              targetConfig->GetRelaxationFactorCHT(), targetVariable[3]);
  }
}
