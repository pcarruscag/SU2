/*!
 * \file CInterface.cpp
 * \brief Main subroutines for MPI transfer of information between zones
 * \author R. Sanchez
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

#include "../../include/interfaces/CInterface.hpp"
#include "../../../Common/include/interface_interpolation/CInterpolator.hpp"
#include "../../../Common/include/CConfig.hpp"
#include "../../../Common/include/geometry/CGeometry.hpp"
#include "../../include/solvers/CSolver.hpp"

CInterface::CInterface() :
  rank(SU2_MPI::GetRank()),
  size(SU2_MPI::GetSize()) {
}

CInterface::CInterface(unsigned short valNVar, unsigned short nConst) :
  rank(SU2_MPI::GetRank()),
  size(SU2_MPI::GetSize()),
  nVar(valNVar) {

  physicalConstants = new su2double[nConst] ();
  donorVariable     = new su2double[valNVar] ();
  targetVariable    = new su2double[valNVar] ();

  /*--- By default, the value is aggregated in the transfer routine ---*/
  valAggregated      = true;
}

CInterface::~CInterface() {

  delete [] physicalConstants;
  delete [] donorVariable;
  delete [] targetVariable;

  delete[] spanValueCoeffTarget;
  delete[] spanLevelDonor;

  delete nextInterface;
}

void CInterface::BroadcastData(const CInterpolator& interpolator,
                               CSolver *donorSolution, CSolver *targetSolution,
                               CGeometry *donorGeometry, CGeometry *targetGeometry,
                               const CConfig *donorConfig, const CConfig *targetConfig) {
  static_assert(su2activematrix::STORAGE == StorageType::RowMajor);

  GetPhysicalConstants(donorSolution, targetSolution, donorGeometry, targetGeometry,
                        donorConfig, targetConfig);

  /*--- Loop over interface markers. ---*/

  for (auto iMarkerInt = 0u; iMarkerInt < donorConfig->GetMarkerNZoneInterface()/2; iMarkerInt++) {

    /*--- Check if this interface connects the two zones, if not continue. ---*/

    const auto markDonor = donorConfig->FindInterfaceMarker(iMarkerInt);
    const auto markTarget = targetConfig->FindInterfaceMarker(iMarkerInt);

    if(!CInterpolator::CheckInterfaceBoundary(markDonor, markTarget)) continue;

    /*--- Count donor vertices on this rank. ---*/

    int nLocalVertexDonor = 0;
    if (markDonor >= 0) {
      for (auto iVertex = 0ul; iVertex < donorGeometry->GetnVertex(markDonor); iVertex++) {
        auto pointDonor = donorGeometry->vertex[markDonor][iVertex]->GetNode();
        /*--- Only domain points are donors. ---*/
        nLocalVertexDonor += donorGeometry->nodes->GetDomain(pointDonor);
      }
    }

    /*--- Gather donor counts and compute total sizes, and displacements (cumulative
     * sums) to perform an Allgatherv of donor indices and variables. ---*/

    vector<int> nAllVertexDonor(size), nAllVarCounts(size), displIdx(size,0), displVar(size);
    SU2_MPI::Allgather(&nLocalVertexDonor, 1, MPI_INT, nAllVertexDonor.data(), 1, MPI_INT, SU2_MPI::GetComm());

    for (int i = 0; i < size; ++i) {
      nAllVarCounts[i] = nAllVertexDonor[i] * nVar;
      if(i) displIdx[i] = displIdx[i-1] + nAllVertexDonor[i-1];
      displVar[i] = displIdx[i] * nVar;
    }

    /*--- Fill send buffers. ---*/

    vector<unsigned long> sendDonorIdx(nLocalVertexDonor);
    su2activematrix sendDonorVar(nLocalVertexDonor, nVar);

    if (markDonor >= 0) {

      /*--- Apply contact resistance if specified. ---*/

      SetContactResistance(donorConfig->GetContactResistance(iMarkerInt));

      for (auto iVertex = 0ul, iSend = 0ul; iVertex < donorGeometry->GetnVertex(markDonor); iVertex++) {
        const auto iPoint = donorGeometry->vertex[markDonor][iVertex]->GetNode();

        /*--- If this processor owns the node. ---*/
        if (donorGeometry->nodes->GetDomain(iPoint)) {

          /*--- Read variables from donor solver.
           *    If in AD test recording mode, keep the current tag, but allow the donor tag while loading the donor variable into Donor_Variable. ---*/
          AD::SetTapeDebugOption(AD::TapeDebugOption::ALLOW_ZONE, donorConfig->GetiZone());

          GetDonorVariable(donorSolution, donorGeometry, donorConfig, markDonor, iVertex, iPoint);

          /*--- Rotate the velocity if the relative-frame sliding plane is active on either side. ---*/
          if (donorConfig->GetBoolRelFrameSlidingPlane() || targetConfig->GetBoolRelFrameSlidingPlane()) {
            if (donorSolution->GetnPrimVar() > 2){
              GetDonorVelocityRotatingFrame(donorConfig, donorGeometry, targetConfig, targetGeometry);
            }
          }

          /*--- If in AD test recording mode, we manually adapt the tag to the target (this) zone and return to strict tag mismatch handling. ---*/
          for (auto iVar = 0u; iVar < nVar; iVar++) {
            AD::SetTagOnVariable(donorVariable[iVar], targetConfig->GetiZone());
          }
          AD::SetTapeDebugOption(AD::TapeDebugOption::ACTIVATE_ALL_ZONES);

          for (auto iVar = 0u; iVar < nVar; iVar++) {
            sendDonorVar(iSend, iVar) = donorVariable[iVar];
          }

          sendDonorIdx[iSend] = donorGeometry->nodes->GetGlobalIndex(iPoint);
          ++iSend;
        }
      }
    }

    /*--- Gather data. ---*/

    const auto nGlobalVertexDonor = displIdx.back() + nAllVertexDonor.back();

    vector<unsigned long> donorIdx(nGlobalVertexDonor);
    su2activematrix donorVar(nGlobalVertexDonor, nVar);

    SU2_MPI::Allgatherv(sendDonorIdx.data(), sendDonorIdx.size(), MPI_UNSIGNED_LONG, donorIdx.data(),
                        nAllVertexDonor.data(), displIdx.data(), MPI_UNSIGNED_LONG, SU2_MPI::GetComm());

    SU2_MPI::Allgatherv(sendDonorVar.data(), sendDonorVar.size(), MPI_DOUBLE, donorVar.data(),
                        nAllVarCounts.data(), displVar.data(), MPI_DOUBLE, SU2_MPI::GetComm());

    /*--- This rank does not need to do more work. ---*/
    if (markTarget < 0) continue;

    /*--- Sort the donor information by index to then use binary searches. ---*/

    vector<size_t> order(donorIdx.size());
    iota(order.begin(), order.end(), 0ul);
    sort(order.begin(), order.end(), [&donorIdx](size_t i, size_t j) {return donorIdx[i] < donorIdx[j];} );

    /*--- inplace permutation. ---*/
    for (size_t i = 0; i < order.size(); ++i) {
      auto j = order[i];
      while (j < i) j = order[j];
      if (i == j) continue;
      swap(donorIdx[i], donorIdx[j]);
      for (auto iVar = 0u; iVar < nVar; ++iVar)
        swap(donorVar(i,iVar), donorVar(j,iVar));
    }

    /*--- Loop over target vertices. ---*/

    for (auto iVertex = 0ul; iVertex < targetGeometry->GetnVertex(markTarget); iVertex++) {
      const auto iPoint = targetGeometry->vertex[markTarget][iVertex]->GetNode();

      if (!targetGeometry->nodes->GetDomain(iPoint)) continue;

      auto& targetVertex = interpolator.targetVertices[markTarget][iVertex];
      const auto nDonorPoints = targetVertex.NDonor();

      InitializeTargetVariable(targetSolution, markTarget, iVertex, nDonorPoints);

      /*--- For the number of donor points. ---*/
      for (auto iDonorPoint = 0ul; iDonorPoint < nDonorPoints; iDonorPoint++) {

        /*--- Get the global index of the donor and the interpolation coefficient. ---*/

        const auto donorGlobalIndex = targetVertex.globalPoint[iDonorPoint];
        const auto donorCoeff = targetVertex.coefficient[iDonorPoint];

        /*--- Find the index of the global donor point in the donor data. ---*/

        const auto idx = lower_bound(donorIdx.begin(), donorIdx.end(), donorGlobalIndex) - donorIdx.begin();
        assert(idx < static_cast<long>(donorIdx.size()));

        /*--- Recover the Target_Variable from the buffer of variables. ---*/
        RecoverTargetVariable(donorVar[idx], donorCoeff);

        /*--- If the value is not directly aggregated in the previous function. ---*/
        if (!valAggregated)
          SetTargetVariable(targetSolution, targetGeometry, targetConfig, markTarget, iVertex, iPoint);
      }

      /*--- If we have aggregated the values in the function RecoverTarget_Variable, the set is outside the loop. ---*/
      if (valAggregated)
        SetTargetVariable(targetSolution, targetGeometry, targetConfig, markTarget, iVertex, iPoint);
    }
  }
}