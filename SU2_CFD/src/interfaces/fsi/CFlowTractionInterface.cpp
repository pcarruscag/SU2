/*!
 * \file CFlowTractionInterface.cpp
 * \brief Declaration and inlines of the class to transfer flow tractions
 *        from a fluid zone into a structural zone.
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

#include "../../../include/interfaces/fsi/CFlowTractionInterface.hpp"
#include "../../../../Common/include/CConfig.hpp"
#include "../../../../Common/include/geometry/CGeometry.hpp"
#include "../../../include/solvers/CSolver.hpp"
#include "../../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../../Common/include/interface_interpolation/CInterpolator.hpp"
#include <unordered_set>

CFlowTractionInterface::CFlowTractionInterface(unsigned short valNVar, unsigned short nConst,
                                               const CConfig *config, bool valConservative) :
  CInterface(valNVar, nConst),
  conservative(valConservative) {
  interfaceType = EnumTransfer::FLOW_TRACTION;
}

void CFlowTractionInterface::Preprocess(const CConfig *flowConfig, const CConfig *structConfig,
                                        CGeometry *structGeometry, CSolver *structSolution) {

  /*--- Clear the tractions only on the markers involved in interface, fluid tractions
   * on other markers can be specified via e.g. the python wrapper. ---*/

  for (auto iMarkerInt = 0u; iMarkerInt < structConfig->GetMarkerNZoneInterface()/2; iMarkerInt++) {
    const auto markDonor = flowConfig->FindInterfaceMarker(iMarkerInt);
    const auto markTarget = structConfig->FindInterfaceMarker(iMarkerInt);

    if(!CInterpolator::CheckInterfaceBoundary(markDonor, markTarget)) continue;
    if (markTarget < 0) continue;

    for (auto iVertex = 0ul; iVertex < structGeometry->GetnVertex(markTarget); iVertex++) {
      const auto iPoint = structGeometry->vertex[markTarget][iVertex]->GetNode();
      if (!structGeometry->nodes->GetDomain(iPoint)) continue;
      su2double zeros[3] = {};
      structSolution->GetNodes()->SetFlowTraction(iPoint, zeros);
    }
  }

  /*--- Compute the constant factor to dimensionalize pressure and shear stress. ---*/
  const su2double *velocityND, *velocityReal;
  su2double densityND,  densityReal, velocity2Real, velocity2ND;

  velocityReal = flowConfig->GetVelocityFreeStream();
  densityReal  = flowConfig->GetDensityFreeStream();

  velocityND = flowConfig->GetVelocityFreeStreamND();
  densityND  = flowConfig->GetDensityFreeStreamND();

  velocity2Real = 0.0;
  velocity2ND   = 0.0;
  for (unsigned short iVar = 0; iVar < nVar; iVar++) {
    velocity2Real += velocityReal[iVar]*velocityReal[iVar];
    velocity2ND   += velocityND[iVar]*velocityND[iVar];
  }

  physicalConstants[0] = densityReal * velocity2Real / ( densityND * velocity2ND );
}

void CFlowTractionInterface::ComputeVertexAreas(const CConfig *config,
                                                CGeometry *geometry,
                                                CSolver *solution) {
  constexpr size_t maxndim = 3;
  const auto nodes = solution->GetNodes();
  const auto nDim = nVar;

  /*--- Compute current area associated with each vertex. ---*/

  vertexArea.clear();
  unordered_set<short> processedMarkers({-1});

  for (auto iMarkerInt = 0; iMarkerInt < config->GetMarkerNZoneInterface()/2; ++iMarkerInt) {
    /*--- Find the marker index associated with the pair. ---*/
    const auto iMarker = config->FindInterfaceMarker(iMarkerInt);
    /*--- The current mpi rank may not have this marker, or it may have been processed already. ---*/
    if (processedMarkers.count(iMarker) > 0) continue;
    processedMarkers.insert(iMarker);

    for (auto iElem = 0u; iElem < geometry->GetnElemBound(iMarker); ++iElem) {
      /*--- Define the boundary element. ---*/
      unsigned long nodeList[N_POINTS_MAXIMUM] = {0};
      su2double coords[N_POINTS_MAXIMUM][maxndim] = {{0.0}};
      bool quad = geometry->bound[iMarker][iElem]->GetVTKType() == QUADRILATERAL;
      auto nNode = quad? 4u : nDim;

      for (auto iNode = 0u; iNode < nNode; ++iNode) {
        nodeList[iNode] = geometry->bound[iMarker][iElem]->GetNode(iNode);
        for (auto iDim = 0u; iDim < nDim; ++iDim)
          coords[iNode][iDim] = geometry->nodes->GetCoord(nodeList[iNode], iDim)+
                                nodes->GetSolution(nodeList[iNode],iDim);
      }

      /*--- Compute the area contribution to each node. ---*/
      su2double normal[maxndim] = {0.0};

      switch (nNode) {
        case 2: GeometryToolbox::LineNormal(coords, normal); break;
        case 3: GeometryToolbox::TriangleNormal(coords, normal); break;
        case 4: GeometryToolbox::QuadrilateralNormal(coords, normal); break;
      }

      su2double area = GeometryToolbox::Norm(maxndim, normal) / nNode;

      /*--- Update area of nodes. ---*/
      for (auto iNode = 0u; iNode < nNode; ++iNode) {
        auto iPoint = nodeList[iNode];
        if (vertexArea.count(iPoint) == 0)
          vertexArea[iPoint] = area;
        else
          vertexArea[iPoint] += area;
      }
    }
  }
}

void CFlowTractionInterface::GetPhysicalConstants(CSolver *flowSolution, CSolver *structSolution,
                                                   CGeometry *flowGeometry, CGeometry *structGeometry,
                                                   const CConfig *flowConfig, const CConfig *structConfig) {

  Preprocess(flowConfig, structConfig, structGeometry, structSolution);

  if (!conservative) ComputeVertexAreas(structConfig, structGeometry, structSolution);

  /*--- Apply a ramp to the transfer of the fluid loads ---*/

  su2double modAmpl = 0.0;
  su2double currentTime = structConfig->GetCurrentUnstTime();

  bool rampLoad = structConfig->GetRampLoad();
  su2double rampTime = structConfig->GetRampTime();

  modAmpl = structSolution->ComputeLoadCoefficient(currentTime, rampTime, structConfig);

  physicalConstants[1] = modAmpl;

  /*--- For static FSI, we cannot apply the ramp like this ---*/
  if (!flowConfig->GetTimeDomain()) {
    physicalConstants[1] = 1.0;
    if (rampLoad) {
      currentTime = static_cast<su2double>(structConfig->GetOuterIter());
      rampTime = static_cast<su2double>(structConfig->GetnIterFSIRamp() - 1);

      modAmpl = structSolution->ComputeLoadCoefficient(currentTime, rampTime, structConfig);
      physicalConstants[1] = modAmpl;
    }
  }

  /*--- Store the force coefficient ---*/
  structSolution->SetForceCoeff(physicalConstants[1]);

}

void CFlowTractionInterface::GetDonorVariable(CSolver *flowSolution, CGeometry *flowGeometry,
                                               const CConfig *flowConfig, unsigned long markerFlow,
                                               unsigned long vertexFlow, unsigned long pointStruct) {

  const auto pointFlow = flowGeometry->vertex[markerFlow][vertexFlow]->GetNode();

  // Get the normal at the vertex: this normal goes inside the fluid domain.
  const su2double* normalFlow = flowGeometry->vertex[markerFlow][vertexFlow]->GetNormal();

  // If we do not want integrated tractions, i.e. forces, we will need to divide by area.
  su2double oneOnArea = 1.0;
  if (!conservative) oneOnArea = 1.0 / GeometryToolbox::Norm(nVar, normalFlow);

  // Retrieve the values of pressure

  CVariable* flowNodes = flowSolution->GetNodes();
  su2double pinf = flowSolution->GetPressureInf();
  su2double pn = flowNodes->GetPressure(pointFlow);

  // Calculate tn in the fluid nodes for the inviscid term --> Units of force (non-dimensional).

  for (auto iVar = 0u; iVar < nVar; iVar++)
    donorVariable[iVar] = -(pn-pinf)*normalFlow[iVar];

  // Calculate tn in the fluid nodes for the viscous term

  if (flowConfig->GetViscous()) {

    su2double viscosity = flowNodes->GetLaminarViscosity(pointFlow);

    su2double tau[3][3];
    CNumerics::ComputeStressTensor(nVar, tau, flowNodes->GetVelocityGradient(pointFlow), viscosity);
    for (auto iVar = 0u; iVar < nVar; iVar++) {
      for (auto jVar = 0u; jVar < nVar; jVar++) {
        // Viscous component in the tn vector --> Units of force (non-dimensional).
        donorVariable[iVar] += tau[iVar][jVar] * normalFlow[jVar];
      }
    }

  }

  // Redimensionalize and take into account ramp transfer of the loads
  for (auto iVar = 0u; iVar < nVar; iVar++) {
    donorVariable[iVar] *= physicalConstants[0] * physicalConstants[1] * oneOnArea;
  }

}

void CFlowTractionInterface::SetTargetVariable(CSolver *feaSolution, CGeometry *feaGeometry,
                                                const CConfig *feaConfig, unsigned long markerStruct,
                                                unsigned long vertexStruct, unsigned long pointStruct) {

  /*--- Add the Flow traction, if consistent interpolation is in use the traction needs to be integrated. ---*/
  if (!conservative) {
    assert(vertexArea.count(pointStruct));
    const auto area = vertexArea.at(pointStruct);
    for (auto iVar = 0u; iVar < nVar; ++iVar) targetVariable[iVar] *= area;
  }

  feaSolution->GetNodes()->AddFlowTraction(pointStruct, targetVariable);
}
