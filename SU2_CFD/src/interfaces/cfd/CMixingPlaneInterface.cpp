/*!
 * \file CMixingPlaneInterface.cpp
 * \brief Declaration and inlines of the class to transfer average solver variables
 *        needed for MixingPlane computation from a generic zone into another one.
 * \author J. Kelly, S. Vitale
 * \version 8.4.0 "Harrier"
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

#include "../../../include/interfaces/cfd/CMixingPlaneInterface.hpp"
#include "../../../Common/include/interface_interpolation/CInterpolator.hpp"
#include "../../../../Common/include/CConfig.hpp"
#include "../../../../Common/include/geometry/CGeometry.hpp"
#include "../../../include/solvers/CSolver.hpp"

CMixingPlaneInterface::CMixingPlaneInterface(unsigned short valNVar, unsigned short nConst) {
  nVar = valNVar;   // Solver vars
  nMixingVars = 8;  // 8 solver vars in turbo MP
  donorVariable = new su2double[nMixingVars]();
  targetVariable = new su2double[nMixingVars]();
  interfaceType = EnumTransfer::MIXING_PLANE;
}

void CMixingPlaneInterface::SetSpanWiseLevels(const CConfig* donorConfig, const CConfig* targetConfig) {
  unsigned short iSpan;
  nSpanMaxAllZones = donorConfig->GetnSpanMaxAllZones();

  spanValueCoeffTarget = new su2double[targetConfig->GetnSpanWiseSections() + 1];
  spanLevelDonor = new unsigned short[targetConfig->GetnSpanWiseSections() + 1];

  for (iSpan = 0; iSpan < targetConfig->GetnSpanWiseSections() + 1; iSpan++) {
    spanValueCoeffTarget[iSpan] = 0.0;
    spanLevelDonor[iSpan] = 1;
  }
}

void CMixingPlaneInterface::BroadcastDataMixingPlane(const CInterpolator& interpolator, CSolver* donorSolution,
                                                     CSolver* targetSolution, CGeometry* donorGeometry,
                                                     CGeometry* targetGeometry, const CConfig* donorConfig,
                                                     const CConfig* targetConfig) {
  static_assert(su2activematrix::STORAGE == StorageType::RowMajor, "");

  /*--- Loop over interface markers. ---*/
  const auto nMarkerInt = donorConfig->GetnMarkerMixingPlaneInterface() / 2;
  for (auto iMarkerInt = 1; iMarkerInt < nMarkerInt + 1; iMarkerInt++) {
    /*--- Find the markers containing the interface ---*/
    short markDonor = donorConfig->FindMixingPlaneInterfaceMarker(donorGeometry->GetnMarker(), iMarkerInt);
    short markTarget = targetConfig->FindMixingPlaneInterfaceMarker(targetGeometry->GetnMarker(), iMarkerInt);

    /*--- Check if this interface connects the two zones, if not continue. ---*/
    if (!CInterpolator::CheckInterfaceBoundary(markDonor, markTarget)) continue;

    // The number of spans is available on every rank
    const auto nSpanDonor = donorConfig->GetnSpanWiseSections();

    /*--- Fill send buffers. ---*/

    su2vector<short> sendDonorMarker(nSpanDonor + 1);
    sendDonorMarker.setConstant(-1);  // Initialize to -1 to identify ranks that do not have the marker
    su2activevector sendDonorVar(static_cast<size_t>(nSpanDonor + 1) * nMixingVars);

    if (markDonor != -1) {
      for (auto iSpan = 0; iSpan < nSpanDonor + 1; iSpan++) {
        GetDonorVariable(donorSolution, donorGeometry, donorConfig, markDonor, iSpan, 0);
        for (auto iVar = 0u; iVar < nMixingVars; iVar++) sendDonorVar[iSpan * nMixingVars + iVar] = donorVariable[iVar];
        sendDonorMarker[iSpan] = markDonor;
      }
    }
#ifdef HAVE_MPI
    /*--- Gather data. ---*/
    const size_t nTotalDonors = static_cast<size_t>(nSpanDonor + 1) * size;  // Number of donor spans across all ranks
    const size_t nSpanDonorVars =
        static_cast<size_t>(nSpanDonor + 1) * nMixingVars;  // Number of variables to be transferred on each rank
    su2vector<short> buffDonorMarker(nTotalDonors);
    su2activevector buffDonorVar(static_cast<unsigned long>(nTotalDonors) *
                                 nMixingVars);  // Total number of variables to be transferred on all ranks

    SU2_MPI::Allgather(sendDonorMarker.data(), nSpanDonor + 1, MPI_SHORT, buffDonorMarker.data(), nSpanDonor + 1,
                       MPI_SHORT, SU2_MPI::GetComm());

    SU2_MPI::Allgather(sendDonorVar.data(), nSpanDonorVars, MPI_DOUBLE, buffDonorVar.data(), nSpanDonorVars, MPI_DOUBLE,
                       SU2_MPI::GetComm());

    for (auto iSize = 0; iSize < size; iSize++) {
      if (buffDonorMarker[static_cast<size_t>(iSize) * static_cast<unsigned long>(nSpanDonor + 1)] != -1) {
        for (auto iSpan = 0; iSpan < nSpanDonor + 1; iSpan++) {
          const size_t spanOffset = static_cast<size_t>(iSpan) * nMixingVars;
          const size_t donorOffset = static_cast<size_t>(iSize) * nSpanDonorVars;
          for (size_t iVar = 0u; iVar < nMixingVars; iVar++)
            sendDonorVar[spanOffset + iVar] = buffDonorVar[donorOffset + spanOffset + iVar];
        }
        markDonor = buffDonorMarker[static_cast<unsigned long>(iSize) * static_cast<unsigned long>(nSpanDonor + 1)];
        break;  // Avoid overwriting
      }
    }
#endif

    /*--- This rank does not need to do more work. ---*/
    if (!(markTarget != -1 && markDonor != -1)) continue;

    /*--- Loop over target spans. ---*/
    unsigned long nTargetSpan = targetConfig->GetnSpanWiseSections() + 1;

    for (auto iTargetSpan = 0ul; iTargetSpan < nTargetSpan; iTargetSpan++) {
      auto& targetSpan = interpolator.targetSpans[iMarkerInt][iTargetSpan];

      /*--- Get the global index of the donor span. ---*/
      const auto donorSpan = targetSpan.donorSpan;

      if ((iTargetSpan == 0) || (iTargetSpan == nTargetSpan) || (iTargetSpan == nTargetSpan - 1)) {
        /*--- Transfer values at hub, shroud and 1D values ---*/
        RecoverTargetSpanEndwall(sendDonorVar, donorSpan);

        SetTargetVariable(targetSolution, targetGeometry, targetConfig, markTarget, iTargetSpan, 0);
      } else {
        /*--- Get the global index of interpolation coefficient. ---*/
        const auto donorCoeff = targetSpan.coefficient;

        /*--- Recover the Target_Variable from the buffer of variables. ---*/
        RecoverTargetSpan(sendDonorVar, donorSpan, donorCoeff);

        SetTargetVariable(targetSolution, targetGeometry, targetConfig, markTarget, iTargetSpan, 0);
      }
    }
  }
}

void CMixingPlaneInterface::GetDonorVariable(CSolver* donorSolution, CGeometry* donorGeometry,
                                             const CConfig* donorConfig, unsigned long markerDonor,
                                             unsigned long spanDonor, unsigned long pointDonor) {
  donorVariable[0] = donorSolution->GetAverageDensity(markerDonor, spanDonor);
  donorVariable[1] = donorSolution->GetAveragePressure(markerDonor, spanDonor);
  donorVariable[2] = donorSolution->GetAverageTurboVelocity(markerDonor, spanDonor)[0];
  donorVariable[3] = donorSolution->GetAverageTurboVelocity(markerDonor, spanDonor)[1];

  if (donorGeometry->GetnDim() == 3) {
    donorVariable[4] = donorSolution->GetAverageTurboVelocity(markerDonor, spanDonor)[2];
  } else {
    donorVariable[4] = -1.0;
  }

  if (donorConfig->GetKindTurbModel() != TurbModel::NONE) {
    donorVariable[5] = donorSolution->GetAverageNu(markerDonor, spanDonor);
    donorVariable[6] = donorSolution->GetAverageKine(markerDonor, spanDonor);
    donorVariable[7] = donorSolution->GetAverageOmega(markerDonor, spanDonor);
  } else {
    donorVariable[5] = -1.0;
    donorVariable[6] = -1.0;
    donorVariable[7] = -1.0;
  }
}

void CMixingPlaneInterface::SetTargetVariable(CSolver* targetSolution, CGeometry* targetGeometry,
                                              const CConfig* targetConfig, unsigned long markerTarget,
                                              unsigned long spanTarget, unsigned long pointTarget) {
  /*--- Set the mixing plane solution with the value of the Target Variable ---*/
  for (unsigned short iVar = 0; iVar < nMixingVars; iVar++) {
    targetSolution->SetMixingState(markerTarget, spanTarget, iVar, targetVariable[iVar]);
  }
}
