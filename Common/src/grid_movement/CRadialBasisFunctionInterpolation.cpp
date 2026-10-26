/*!
 * \file CRadialBasisFunctionInterpolation.cpp
 * \brief Subroutines for moving mesh volume elements using Radial Basis Function interpolation.
 * \author F. van Steen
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

#include "../../include/grid_movement/CRadialBasisFunctionInterpolation.hpp"
#include "../../include/interface_interpolation/CRadialBasisFunction.hpp"
#include "../../include/toolboxes/geometry_toolbox.hpp"
#include "../../include/adt/CADTPointsOnlyClass.hpp"
#include "../../include/toolboxes/CSymmetricMatrix.hpp"

CRadialBasisFunctionInterpolation::CRadialBasisFunctionInterpolation(CGeometry* geometry, CConfig* config)
    : CVolumetricMovement(geometry) {}

CRadialBasisFunctionInterpolation::~CRadialBasisFunctionInterpolation() {
  for (auto*& ptr : boundNodes) {
    delete ptr;
    ptr = nullptr;
  }
}

void CRadialBasisFunctionInterpolation::SetVolumeDeformation(CGeometry* geometry, CConfig* config, bool updateGeo,
                                                             bool derivative, bool forwardProjectionDerivative) {
  /*--- Retrieve type of RBF and its support radius ---*/

  const auto kindRBF = config->GetKindRadialBasisFunction();
  const su2double radius = config->GetRadialBasisFunctionParameter();

  su2double minVolume, maxVolume;

  /*--- Retrieving number of deformation steps and screen output from config ---*/

  const auto nonlinearIter = config->GetGridDefNonlinearIter();
  auto screenOutput = config->GetDeformOutput();

  /*--- Disable the screen output if we're running SU2_CFD ---*/

  if (config->GetKindSU2() == Su2Component::SU2_CFD && !derivative) screenOutput = false;
  if (config->GetSmoothGradient()) screenOutput = true;

  /*--- Determining the boundary and internal nodes. Setting the control nodes. ---*/
  SetBoundNodes(geometry, config);

  vector<unsigned long> internalNodes;
  SetInternalNodes(geometry, config, internalNodes);

  SetCtrlNodes(config);

  /*--- Looping over the number of deformation iterations ---*/
  for (auto iNonlinearIter = 0ul; iNonlinearIter < nonlinearIter; iNonlinearIter++) {
    /*--- Compute min volume in the entire mesh. ---*/

    const std::string areaOrVol = nDim == 2 ? "area: " : "volume: ";

    ComputeDeformingElementVolume(geometry, minVolume, maxVolume, screenOutput);
    if (rank == MASTER_NODE && screenOutput)
      cout << "Min. " << areaOrVol << minVolume << ", max. " << areaOrVol << maxVolume << ".\n";

    /*--- Solving the RBF system, resulting in the interpolation coefficients ---*/
    SolveRBFSystem(geometry, config, kindRBF, radius);

    /*--- Updating the coordinates of the grid ---*/
    UpdateGridCoord(geometry, config, kindRBF, radius, internalNodes);

    if (updateGeo) {
      UpdateDualGrid(geometry, config);
    }

    /*--- Check for failed deformation (negative volumes). ---*/

    ComputeDeformingElementVolume(geometry, minVolume, maxVolume, screenOutput);

    /*--- Calculate amount of nonconvex elements ---*/

    ComputenNonconvexElements(geometry, screenOutput);

    if (rank == MASTER_NODE && screenOutput) {
      cout << "Non-linear iter: " << iNonlinearIter + 1 << "/" << nonlinearIter << ". ";
      cout << "Min. " << areaOrVol << minVolume << ".\n";
    }
  }
}

void CRadialBasisFunctionInterpolation::SolveRBFSystem(CGeometry* geometry, CConfig* config, const RadialBasis& type,
                                                       const su2double radius) {
  /*--- In case of data reduction an iterative greedy algorithm is applied
          to perform the interpolation with a reduced set of control nodes.
          Otherwise with a full set of control nodes. ---*/
  const auto& rbfParam = config->GetRBFParam();

  if (rbfParam.dataReduction) {
    /*--- Error tolerance for the data reduction tolerance ---*/
    const su2double dataReductionTolerance = rbfParam.greedyTolerance;

    /*--- Local maximum error node and corresponding maximum error  ---*/
    unsigned long maxErrorNodeLocal;
    su2double maxErrorLocal{0};

    /*--- Obtaining the initial maximum error nodes, which are found based on the maximum applied deformation. */
    if (controlNodes->empty()) {
      GetInitMaxErrorNode(geometry, config, maxErrorNodeLocal, maxErrorLocal);
      SU2_MPI::Allreduce(&maxErrorLocal, &maxErrorGlobal, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
    }

    /*--- Number of greedy iterations. ---*/
    unsigned short greedyIter = 0;

    if (rank == MASTER_NODE) {
      cout << "Greedy iteration, Max error, Global nr. of ctrl nodes.\n";
    }

    /*--- While the maximum error is above the tolerance, data reduction algorithm is continued. ---*/
    while (maxErrorGlobal > dataReductionTolerance || greedyIter == 0) {
      /*--- In case of a nonzero local error, control nodes are added ---*/
      if (maxErrorLocal > 0) {
        AddControlNode(maxErrorNodeLocal);
      }

      /*--- Obtaining the global number of control nodes. ---*/
      ComputeNCtrlNodesGlobal();

      /*--- Obtaining the interpolation coefficients. ---*/
      GetInterpCoeffs(geometry, config, type, radius);

      /*--- Determining the interpolation error, of the non-control boundary nodes. ---*/
      GetInterpError(geometry, config, type, radius, maxErrorNodeLocal, maxErrorLocal);
      SU2_MPI::Allreduce(&maxErrorLocal, &maxErrorGlobal, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());

      if (rank == MASTER_NODE) {
        cout << "  " << greedyIter << "  " << maxErrorGlobal << "  " << nCtrlNodesGlobal << "\n";
      }
      greedyIter++;
    }
  } else {
    /*--- Obtaining the interpolation coefficients. ---*/
    GetInterpCoeffs(geometry, config, type, radius);
  }
}

void CRadialBasisFunctionInterpolation::GetInterpCoeffs(CGeometry* geometry, CConfig* config, const RadialBasis& type,
                                                        const su2double radius) {
  /*--- Obtaining the control nodes coordinates and distributing over all processes. ---*/
  SetCtrlNodeCoords(geometry);

  /*--- Obtaining the deformation of the control nodes. ---*/
  SetDeformation(geometry, config);

  /*--- Computation of the (inverse) interpolation matrix. ---*/
  su2passivematrix invInterpMat;
  ComputeInterpolationMatrix(geometry, type, radius, invInterpMat);

  /*--- Obtaining the interpolation coefficients. ---*/
  ComputeInterpCoeffs(invInterpMat);
}

void CRadialBasisFunctionInterpolation::SetBoundNodes(CGeometry* geometry, CConfig* config) {
  /*--- Storing of the local node, marker and vertex information of the boundary nodes ---*/

  /*--- Looping over the markers ---*/
  for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
    /*--- Checking if not internal or send/receive marker ---*/
    if (!config->GetMarkerAllDeformMeshInternal(iMarker) && !config->GetMarkerAllSendRecv(iMarker)) {
      /*--- Looping over the vertices of marker ---*/
      for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        /*--- Node in consideration ---*/
        auto iNode = geometry->vertex[iMarker][iVertex]->GetNode();

        /*--- Check whether node is part of the subdomain and not shared with a receiving marker (for parallel
         * computation) ---*/
        if (geometry->nodes->GetDomain(iNode)) {
          boundNodes.push_back(new CRadialBasisFunctionNode(iNode, iMarker, iVertex));
        }
      }
    }
  }

  /*--- Sorting of the boundary nodes based on their index ---*/
  const auto smallerIndex = [](const CRadialBasisFunctionNode* a, const CRadialBasisFunctionNode* b) {
    return a->GetIndex() < b->GetIndex();
  };
  sort(boundNodes.begin(), boundNodes.end(), smallerIndex);

  /*--- Obtaining unique set ---*/
  const auto equalIndex = [](const CRadialBasisFunctionNode* a, const CRadialBasisFunctionNode* b) {
    return a->GetIndex() == b->GetIndex();
  };
  boundNodes.resize(std::distance(boundNodes.begin(), unique(boundNodes.begin(), boundNodes.end(), equalIndex)));
}

void CRadialBasisFunctionInterpolation::SetCtrlNodes(CConfig* config) {
  /*--- Assigning the control nodes based on whether data reduction is applied or not. ---*/
  if (config->GetRBFParam().dataReduction) {
    /*--- Control nodes are an empty set ---*/
    controlNodes = &reducedControlNodes;
  } else {
    /*--- Control nodes are the boundary nodes ---*/
    controlNodes = &boundNodes;
  }

  /*--- Obtaining the total number of control nodes. ---*/
  ComputeNCtrlNodesGlobal();
}

void CRadialBasisFunctionInterpolation::ComputeInterpolationMatrix(CGeometry* geometry, const RadialBasis& type,
                                                                   const su2double radius,
                                                                   su2passivematrix& invInterpMat) {
  /*--- In case of parallel computation, the interpolation coefficients are computed on the master node ---*/

  if (rank == MASTER_NODE) {
    CSymmetricMatrix interpMat;

    /*--- Initialization of the interpolation matrix ---*/
    interpMat.Initialize(nCtrlNodesGlobal);

    /*--- Construction of the interpolation matrix.
      Since this matrix is symmetric only upper halve has to be considered ---*/

    /*--- Looping over the target nodes ---*/
    for (auto iNode = 0ul; iNode < nCtrlNodesGlobal; iNode++) {
      /*--- Looping over the control nodes ---*/
      for (auto jNode = iNode; jNode < nCtrlNodesGlobal; jNode++) {
        /*--- Distance between nodes ---*/
        auto dist = GeometryToolbox::Distance(nDim, ctrlCoords[iNode], ctrlCoords[jNode]);

        /*--- Evaluation of RBF ---*/
        interpMat(iNode, jNode) = SU2_TYPE::GetValue(CRadialBasisFunction::GetRadialBasisValue(type, radius, dist));
      }
    }

    /*--- Obtaining lower halve using symmetry ---*/
    const bool kernelIsSPD = (type == RadialBasis::WENDLAND_C2) || (type == RadialBasis::GAUSSIAN) ||
                             (type == RadialBasis::INV_MULTI_QUADRIC);

    /*--- inverting the interpolation matrix ---*/
    interpMat.Invert(kernelIsSPD);
    invInterpMat = interpMat.StealData();
  }
}

void CRadialBasisFunctionInterpolation::SetDeformation(CGeometry* geometry, CConfig* config) {
  /*--- Initialization of the deformation vector ---*/
  su2activematrix localDeformation(controlNodes->size(), nDim);

  /*--- If requested (no by default) impose the surface deflections in
    increments and solve the grid deformation with
    successive small deformations. ---*/
  const su2double varIncrement = 1.0 / config->GetGridDefNonlinearIter();

  /*--- Loop over the control nodes ---*/
  for (auto iNode = 0ul; iNode < controlNodes->size(); iNode++) {
    const auto iMarker = (*controlNodes)[iNode]->GetMarker();

    /*--- Setting nonzero displacement of the deformation markers, else setting zero displacement for static markers
     * ---*/
    if (IsDeformationMarker(config, iMarker)) {
      for (auto iDim = 0u; iDim < nDim; iDim++) {
        localDeformation(iNode, iDim) = SU2_TYPE::GetValue(
            geometry->vertex[iMarker][(*controlNodes)[iNode]->GetVertex()]->GetVarCoord()[iDim] * varIncrement);
      }
    } else {
      for (auto iDim = 0u; iDim < nDim; iDim++) {
        localDeformation(iNode, iDim) = 0.0;
      }
    }
  }

  /*--- In case of a parallel computation, the deformation of all control nodes is send to the master process ---*/
#ifdef HAVE_MPI

  /*--- Local size ---*/
  unsigned long localSize = localDeformation.size();

  /*--- Array containing the local number of control nodes ---*/
  std::vector<unsigned long> localSizesArr(size);

  /*--- gathering local control node coordinate sizes on all processes. ---*/
  SU2_MPI::Allgather(&localSize, 1, MPI_UNSIGNED_LONG, localSizesArr.data(), 1, MPI_UNSIGNED_LONG, SU2_MPI::GetComm());

  /*--- Gathering all deformation vectors on the master node ---*/
  if (rank == MASTER_NODE) {
    /*--- resizing the global deformation vector. ---*/
    ctrlNodeDeformation.resize(nCtrlNodesGlobal, nDim);

    /*--- Receiving the local deformation vector from other processes ---*/
    unsigned long startIdx = 0;
    for (auto iProc = 0; iProc < size; iProc++) {
      if (iProc != MASTER_NODE) {
        SU2_MPI::Recv(ctrlNodeDeformation.data() + startIdx, localSizesArr[iProc], MPI_DOUBLE, iProc, 0,
                      SU2_MPI::GetComm(), MPI_STATUS_IGNORE);
      } else {
        for (auto i = 0ul; i < localDeformation.size(); ++i) {
          ctrlNodeDeformation.data()[startIdx + i] = localDeformation.data()[i];
        }
      }
      startIdx += localSizesArr[iProc];
    }
  } else {
    /*--- Sending the local deformation vector to the master node ---*/
    SU2_MPI::Send(localDeformation.data(), localDeformation.size(), MPI_DOUBLE, MASTER_NODE, 0, SU2_MPI::GetComm());
    ctrlNodeDeformation = std::move(localDeformation);
  }
#endif
}

void CRadialBasisFunctionInterpolation::SetInternalNodes(CGeometry* geometry, CConfig* config,
                                                         vector<unsigned long>& internalNodes) {
  /*--- Looping over all nodes and check if part of domain and not on boundary ---*/
  for (auto iNode = 0ul; iNode < geometry->GetnPoint(); iNode++) {
    if (!geometry->nodes->GetBoundary(iNode)) {
      internalNodes.push_back(iNode);
    }
  }

  /*--- Adding nodes on markers considered as internal nodes ---*/
  for (auto iMarker = 0u; iMarker < geometry->GetnMarker(); iMarker++) {
    /*--- Check if marker is considered as internal nodes ---*/
    if (config->GetMarkerAllDeformMeshInternal(iMarker)) {
      /*--- Loop over marker vertices ---*/
      for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        /*--- Local node index ---*/
        auto iNode = geometry->vertex[iMarker][iVertex]->GetNode();

        /*--- if not among the boundary nodes ---*/
        if (find_if(boundNodes.begin(), boundNodes.end(),
                    [&](CRadialBasisFunctionNode* i) { return i->GetIndex() == iNode; }) == boundNodes.end()) {
          internalNodes.push_back(iNode);
        }
      }
    }
  }

  /*--- In case of a parallel computation, the nodes on the send/receive markers are included as internal nodes
          if they are not already a boundary node with known deformation ---*/

#ifdef HAVE_MPI
  /*--- Looping over the markers ---*/
  for (auto iMarker = 0u; iMarker < geometry->GetnMarker(); iMarker++) {
    /*--- If send or receive marker ---*/
    if (config->GetMarkerAllSendRecv(iMarker)) {
      /*--- Loop over marker vertices ---*/
      for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        /*--- Local node index ---*/
        auto iNode = geometry->vertex[iMarker][iVertex]->GetNode();

        /*--- if not among the boundary nodes ---*/
        if (find_if(boundNodes.begin(), boundNodes.end(),
                    [&](CRadialBasisFunctionNode* i) { return i->GetIndex() == iNode; }) == boundNodes.end()) {
          internalNodes.push_back(iNode);
        }
      }
    }
  }

  /*--- sorting of the local indices ---*/
  sort(internalNodes.begin(), internalNodes.end());

  /*--- Obtaining unique set of internal nodes ---*/
  internalNodes.resize(std::distance(internalNodes.begin(), unique(internalNodes.begin(), internalNodes.end())));
#endif
}

void CRadialBasisFunctionInterpolation::ComputeInterpCoeffs(su2passivematrix& invInterpMat) {
  /*--- resizing the interpolation coefficient vector ---*/
  interpCoeff.resize(nCtrlNodesGlobal, nDim) = su2double(0.0);

  /*--- Coefficients are found on the master process. Resulting coefficient is found by summing the
    multiplications of inverse interpolation matrix entries with deformation ---*/
  if (rank == MASTER_NODE) {
    for (auto iNode = 0ul; iNode < nCtrlNodesGlobal; iNode++) {
      for (auto jNode = 0ul; jNode < nCtrlNodesGlobal; jNode++) {
        for (auto iDim = 0u; iDim < nDim; iDim++) {
          interpCoeff(iNode, iDim) += invInterpMat(iNode, jNode) * ctrlNodeDeformation(jNode, iDim);
        }
      }
    }
  }

/*--- Broadcasting the interpolation coefficients ---*/
#ifdef HAVE_MPI
  SU2_MPI::Bcast(interpCoeff.data(), interpCoeff.size(), MPI_DOUBLE, MASTER_NODE, SU2_MPI::GetComm());
#endif
}

void CRadialBasisFunctionInterpolation::UpdateGridCoord(CGeometry* geometry, CConfig* config, const RadialBasis& type,
                                                        const su2double radius,
                                                        const vector<unsigned long>& internalNodes) {
  if (rank == MASTER_NODE) {
    cout << "Updating the grid coordinates.\n";
  }
  /*--- Update of internal node coordinates ---*/
  UpdateInternalCoords(geometry, type, radius, internalNodes);

  /*--- Update of boundary node coordinates ---*/
  UpdateBoundCoords(geometry, config, type, radius);
}

void CRadialBasisFunctionInterpolation::UpdateInternalCoords(CGeometry* geometry, const RadialBasis& type,
                                                             const su2double radius,
                                                             const vector<unsigned long>& internalNodes) {
  /*--- Loop over the internal nodes ---*/
  for (auto iNode = 0ul; iNode < internalNodes.size(); iNode++) {
    su2double varCoord[3] = {0.0};

    /*--- Loop for contribution of each control node ---*/
    for (auto jNode = 0ul; jNode < nCtrlNodesGlobal; jNode++) {
      /*--- Determine distance between considered internal and control node ---*/
      auto dist = GeometryToolbox::Distance(nDim, ctrlCoords[jNode], geometry->nodes->GetCoord(internalNodes[iNode]));

      /*--- Evaluate RBF based on distance ---*/
      auto rbf = SU2_TYPE::GetValue(CRadialBasisFunction::GetRadialBasisValue(type, radius, dist));

      /*--- Add contribution to total coordinate variation ---*/
      for (auto iDim = 0u; iDim < nDim; iDim++) {
        varCoord[iDim] += rbf * interpCoeff(jNode, iDim);
      }
    }

    /*--- Apply the coordinate variation and resetting the varCoord vector to zero ---*/
    for (auto iDim = 0u; iDim < nDim; iDim++) {
      geometry->nodes->AddCoord(internalNodes[iNode], iDim, varCoord[iDim]);
    }
  }
}

void CRadialBasisFunctionInterpolation::UpdateBoundCoords(CGeometry* geometry, CConfig* config, const RadialBasis& type,
                                                          const su2double radius) {
  /*--- In case of data reduction, the non-control boundary nodes are treated as if they where internal nodes ---*/
  if (config->GetRBFParam().dataReduction) {
    /*--- Looping over the non selected boundary nodes ---*/
    for (auto iNode = 0ul; iNode < boundNodes.size(); iNode++) {
      su2double varCoord[3] = {0.0};

      /*--- Finding contribution of each control node ---*/
      for (auto jNode = 0ul; jNode < nCtrlNodesGlobal; jNode++) {
        /*--- Distance of non-selected boundary node to control node ---*/
        auto dist = GeometryToolbox::Distance(nDim, ctrlCoords[jNode],
                                              geometry->nodes->GetCoord(boundNodes[iNode]->GetIndex()));

        /*--- Evaluation of the radial basis function based on the distance ---*/
        auto rbf = SU2_TYPE::GetValue(CRadialBasisFunction::GetRadialBasisValue(type, radius, dist));

        /*--- Computing and add the resulting coordinate variation ---*/
        for (auto iDim = 0u; iDim < nDim; iDim++) {
          varCoord[iDim] += rbf * interpCoeff(jNode, iDim);
        }
      }

      /*--- Applying the coordinate variation and resetting the varCoord vector ---*/
      for (auto iDim = 0u; iDim < nDim; iDim++) {
        geometry->nodes->AddCoord(boundNodes[iNode]->GetIndex(), iDim, varCoord[iDim]);
      }
    }
  }

  /*--- Applying the surface deformation, which are stored in the deformation vector ---*/
  for (auto jNode = 0ul; jNode < controlNodes->size(); jNode++) {
    if (IsDeformationMarker(config, (*controlNodes)[jNode]->GetMarker())) {
      for (auto iDim = 0u; iDim < nDim; iDim++) {
        geometry->nodes->AddCoord((*controlNodes)[jNode]->GetIndex(), iDim, ctrlNodeDeformation(jNode, iDim));
      }
    }
  }
}

void CRadialBasisFunctionInterpolation::GetInitMaxErrorNode(CGeometry* geometry, CConfig* config,
                                                            unsigned long& maxErrorNodeLocal,
                                                            su2double& maxErrorLocal) {
  /*--- Set max error to zero ---*/
  maxErrorLocal = 0.0;

  /*--- Loop over the nodes ---*/
  for (auto iNode = 0ul; iNode < boundNodes.size(); iNode++) {
    /*--- Compute to squared norm of the deformation ---*/
    su2double normSquaredDeformation = GeometryToolbox::SquaredNorm(
        nDim, geometry->vertex[boundNodes[iNode]->GetMarker()][boundNodes[iNode]->GetVertex()]->GetVarCoord());

    /*--- In case squared norm deformation is larger than the error, update the error ---*/
    if (normSquaredDeformation > maxErrorLocal) {
      maxErrorLocal = normSquaredDeformation;
      maxErrorNodeLocal = iNode;
    }
  }

  /*--- Account for the possibility of applying the deformation in multiple steps ---*/
  maxErrorLocal = sqrt(maxErrorLocal) / config->GetGridDefNonlinearIter();
}

void CRadialBasisFunctionInterpolation::SetCtrlNodeCoords(CGeometry* geometry) {
  /*--- The coordinates of all control nodes are made available on all processes ---*/

  /*--- resizing the matrix containing the global control node coordinates ---*/
  ctrlCoords.resize(nCtrlNodesGlobal, nDim);

  /*--- Array containing the local control node coordinates ---*/
  su2activematrix localCoords(controlNodes->size(), nDim);

  /*--- Storing local control node coordinates ---*/
  for (auto iNode = 0ul; iNode < controlNodes->size(); iNode++) {
    const auto* coord = geometry->nodes->GetCoord((*controlNodes)[iNode]->GetIndex());
    for (auto iDim = 0u; iDim < nDim; iDim++) {
      localCoords(iNode, iDim) = coord[iDim];
    }
  }

  /*--- Gathering local control node coordinate sizes on all processes. ---*/
  std::vector<int> localCoordsSizes(size);
  int localCoordsSize = localCoords.size();
  SU2_MPI::Allgather(&localCoordsSize, 1, MPI_INT, localCoordsSizes.data(), 1, MPI_INT, SU2_MPI::GetComm());

  /*--- Array containing the starting indices for the allgatherv operation */
  std::vector<int> disps(size, 0);

  for (auto iProc = 1; iProc < size; iProc++) {
    disps[iProc] = disps[iProc - 1] + localCoordsSizes[iProc - 1];
  }

  /*--- Distributing global control node coordinates among all processes ---*/
  SU2_MPI::Allgatherv(localCoords.data(), localCoordsSize, MPI_DOUBLE, ctrlCoords.data(), localCoordsSizes.data(),
                      disps.data(), MPI_DOUBLE, SU2_MPI::GetComm());
}

void CRadialBasisFunctionInterpolation::GetInterpError(CGeometry* geometry, CConfig* config, const RadialBasis& type,
                                                       const su2double radius, unsigned long& maxErrorNodeLocal,
                                                       su2double& maxErrorLocal) {
  /*--- Array containing the local error ---*/
  su2double localError[3] = {0.0};

  /*--- Magnitude of the local maximum error ---*/
  maxErrorLocal = 0.0;

  /*--- Loop over non-selected boundary nodes ---*/
  for (auto iNode = 0ul; iNode < boundNodes.size(); iNode++) {
    /*--- Compute nodal error ---*/
    GetNodalError(geometry, config, type, radius, iNode, localError);

    /*--- Setting error ---*/
    boundNodes[iNode]->SetError(localError, nDim);

    /*--- Compute error magnitude and update local maximum error if necessary ---*/
    su2double errorMagnitude = GeometryToolbox::Norm(nDim, localError);
    if (errorMagnitude > maxErrorLocal) {
      maxErrorLocal = errorMagnitude;
      maxErrorNodeLocal = iNode;
    }
  }
}

void CRadialBasisFunctionInterpolation::GetNodalError(CGeometry* geometry, CConfig* config, const RadialBasis& type,
                                                      const su2double radius, unsigned long iNode,
                                                      su2double* localError) {
  /*--- If requested (no by default) impose the surface deflections in increments ---*/
  const su2double varIncrement = 1.0 / config->GetGridDefNonlinearIter();

  /*--- If node is part of a moving boundary then the error is defined as the difference
           between the found and prescribed displacements. Thus, here the displacement is substracted from the error
     ---*/
  if (IsDeformationMarker(config, boundNodes[iNode]->GetMarker())) {
    auto displacement = geometry->vertex[boundNodes[iNode]->GetMarker()][boundNodes[iNode]->GetVertex()]->GetVarCoord();

    for (auto iDim = 0u; iDim < nDim; iDim++) {
      localError[iDim] = -displacement[iDim] * varIncrement;
    }
  } else {
    for (auto iDim = 0u; iDim < nDim; iDim++) {
      localError[iDim] = 0;
    }
  }

  /*--- Resulting displacement from the RBF interpolation is added to the error ---*/

  /*--- Finding contribution of each control node ---*/
  for (auto jNode = 0ul; jNode < nCtrlNodesGlobal; jNode++) {
    /*--- Distance between non-selected boundary node and control node ---*/
    auto dist =
        GeometryToolbox::Distance(nDim, ctrlCoords[jNode], geometry->nodes->GetCoord(boundNodes[iNode]->GetIndex()));

    /*--- Evaluation of Radial Basis Function ---*/
    auto rbf = SU2_TYPE::GetValue(CRadialBasisFunction::GetRadialBasisValue(type, radius, dist));

    /*--- Add contribution to error ---*/
    for (auto iDim = 0u; iDim < nDim; iDim++) {
      localError[iDim] += rbf * interpCoeff(jNode, iDim);
    }
  }
}

void CRadialBasisFunctionInterpolation::AddControlNode(unsigned long maxErrorNode) {
  /*--- Addition of node to the reduced set of control nodes ---*/
  reducedControlNodes.push_back(boundNodes[maxErrorNode]);

  /*--- Removal of node among the non-selected boundary nodes ---*/
  boundNodes.erase(boundNodes.begin() + maxErrorNode);
}

void CRadialBasisFunctionInterpolation::ComputeNCtrlNodesGlobal() {
  /*--- Determining the global number of control nodes ---*/

  /*--- Local number of control nodes ---*/
  auto localNControlNodes = controlNodes->size();

  /*--- Summation of local number of control nodes ---*/
  SU2_MPI::Allreduce(&localNControlNodes, &nCtrlNodesGlobal, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
}
