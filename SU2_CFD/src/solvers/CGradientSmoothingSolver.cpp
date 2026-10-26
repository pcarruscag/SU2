/*!
 * \file CGradientSmoothing.cpp
 * \brief Main solver routines for the gradient smoothing problem.
 * \author T. Dick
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

#include <algorithm>

#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../include/solvers/CGradientSmoothingSolver.hpp"
#include "../../include/variables/CSobolevSmoothingVariable.hpp"

/*!
 * \namespace CGradientSmoothingSolverDetails
 * \brief Namespace to hide helper functions used by the CGradientSmoothingSolver class.
 */
namespace CGradientSmoothingSolverDetails {

template <typename Scalar>
void WriteVectorToGeometry(CGeometry* geometry, const CSysVector<Scalar>& vector) {
  for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); iPoint++) {
    for (auto iDim = 0u; iDim < geometry->GetnDim(); iDim++) {
      geometry->SetSensitivity(iPoint, iDim, vector(iPoint, iDim));
    }
  }
}

template <typename Scalar>
void ReadVectorToGeometry(const CGeometry* geometry, CSysVector<Scalar>& vector) {
  for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); iPoint++) {
    for (auto iDim = 0u; iDim < geometry->GetnDim(); iDim++) {
      vector(iPoint, iDim) = SU2_TYPE::GetValue(geometry->GetSensitivity(iPoint, iDim));
    }
  }
}
}  // namespace CGradientSmoothingSolverDetails

CGradientSmoothingSolver::CGradientSmoothingSolver(CGeometry* geometry, CConfig* config)
    : CFEASolverBase(LinearSolverMode::GRADIENT_MODE) {
  SU2_ZONE_SCOPED
  unsigned int markerCount = 0;
  unsigned long iPoint;

  /*--- This solver does not perform recording operations --*/
  adjoint = false;

  /*--- General geometric settings ---*/
  nDim = geometry->GetnDim();
  nPoint = geometry->GetnPoint();
  nPointDomain = geometry->GetnPointDomain();
  nElement = geometry->GetnElem();

  /*--- Initialize the element container and assign the kind of each element ---*/

  elementContainer = new CElement**[MAX_TERMS]();
  for (unsigned int iTerm = 0; iTerm < MAX_TERMS; iTerm++) elementContainer[iTerm] = new CElement*[MAX_FE_KINDS]();

  for (unsigned int iKind = 0; iKind < MAX_FE_KINDS; iKind++) {
    elementContainer[GRAD_TERM][iKind] = nullptr;
  }

  if (nDim == 2) {
    elementContainer[GRAD_TERM][EL_TRIA] = new CTRIA1();
    elementContainer[GRAD_TERM][EL_QUAD] = new CQUAD4();
    elementContainer[GRAD_TERM][EL_TRIA2] = new CTRIA3();
  } else if (nDim == 3) {
    elementContainer[GRAD_TERM][EL_TETRA] = new CTETRA1();
    elementContainer[GRAD_TERM][EL_HEXA] = new CHEXA8();
    elementContainer[GRAD_TERM][EL_PYRAM] = new CPYRAM5();
    elementContainer[GRAD_TERM][EL_PRISM] = new CPRISM6();
    elementContainer[GRAD_TERM][EL_TETRA2] = new CTETRA4();
    elementContainer[GRAD_TERM][EL_PYRAM2] = new CPYRAM6();
  }

  /*--- For operations on surfaces we initialize the structures for nDim-1 ---*/
  if (config->GetSmoothOnSurface()) {
    if (nDim == 2) {
      elementContainer[GRAD_TERM][EL_LINE] = new CLINE();
    } else if (nDim == 3) {
      elementContainer[GRAD_TERM][EL_TRIA] = new CTRIA1();
      elementContainer[GRAD_TERM][EL_QUAD] = new CQUAD4();
      elementContainer[GRAD_TERM][EL_TRIA2] = new CTRIA3();
    }
  }

  /*--- initializations for linear equation systems ---*/
  std::optional<unsigned short> overridePrec =
      config->GetSmoothGradient() ? std::optional<unsigned short>{config->GetKindGradLinearSolverPrec()} : std::nullopt;
  if (!config->GetSmoothOnSurface()) {
    nVar = config->GetSmoothSepDim() ? 1 : nDim;
    linSysSol.Initialize(nPoint, nPointDomain, nVar, 0.0);
    linSysRes.Initialize(nPoint, nPointDomain, nVar, 0.0);
    jacobian.Initialize(nPoint, nPointDomain, nVar, nVar, false, geometry, config, false, false, overridePrec);
  } else {
    if (config->GetSobMode() == EnumSobolevModus::PARAM_LEVEL_COMPLETE) {
      jacobian.Initialize(nPoint, nPointDomain, nDim, nDim, false, geometry, config, false, false, overridePrec);
    } else {
      linSysSol.Initialize(nPoint, nPointDomain, 1, 0.0);
      linSysRes.Initialize(nPoint, nPointDomain, 1, 0.0);
      jacobian.Initialize(nPoint, nPointDomain, 1, 1, false, geometry, config, false, false, overridePrec);
    }
    visited.resize(geometry->GetnPoint(), false);
  }

  /*--- vectors needed for projection when working on the complete system ---*/
  if (config->GetSobMode() == EnumSobolevModus::PARAM_LEVEL_COMPLETE ||
      config->GetSobMode() == EnumSobolevModus::ONLY_GRAD || config->GetSobMode() == EnumSobolevModus::MESH_LEVEL) {
    activeCoord.Initialize(nPoint, nPointDomain, nDim, 0.0);
    helperVecIn.Initialize(nPoint, nPointDomain, nDim, 0.0);
    helperVecOut.Initialize(nPoint, nPointDomain, nDim, 0.0);
    helperVecAux.Initialize(nPoint, nPointDomain, nDim, 0.0);
  }

  /*--- Initialize the CVariable structure holding solution data ---*/
  nodes = new CSobolevSmoothingVariable(nPoint, nDim, config);
  SetBaseClassPointerToNodes();

  /*--- Initialize the boundary of the boundary ---*/
  if (config->GetSmoothOnSurface()) {
    /*--- check which points are in more than one physical boundary ---*/
    for (iPoint = 0; iPoint < nPoint; iPoint++) {
      for (unsigned int iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
        if (config->GetMarkerAllKindBC(iMarker) != SEND_RECEIVE) {
          long iVertex = geometry->nodes->GetVertex(iPoint, iMarker);
          if (iVertex >= 0) {
            markerCount++;
          }
        }
      }
      if (markerCount >= 2) {
        nodes->MarkAsBoundaryPoint(iPoint);
      }
      markerCount = 0;
    }
  }
  nodes->AllocateBoundaryVariables();

  /*--- vector for the parameter gradient ---*/
  deltaP.resize(config->GetnDVTotal(), 0.0);

  /*--- set the solver name for output purposes ---*/
  solverName = "SOBOLEV";
}

CGradientSmoothingSolver::~CGradientSmoothingSolver() {
  SU2_ZONE_SCOPED

  delete nodes;
}

void CGradientSmoothingSolver::ApplyGradientSmoothingVolume(CGeometry* geometry, CNumerics* numerics,
                                                            const CConfig* config) {
  SU2_ZONE_SCOPED
  /*--- current dimension if we run consecutive on each dimension ---*/
  unsigned int iDim = 0;

  /*--- Set vector and sparse matrix to 0 ---*/
  linSysSol.SetValZero();
  linSysRes.SetValZero();
  jacobian.SetValZero();

  /*--- Compute the stiffness matrix for the smoothing operator. ---*/
  Compute_StiffMatrix(geometry, numerics, config);

  /*--- Impose boundary conditions to the RHS and solve the system. ---*/
  if (config->GetSmoothSepDim()) {
    for (iDim = 0; iDim < nDim; iDim++) {
      SetCurrentDim(iDim);

      ComputeResidual(geometry, config);

      ImposeBC(geometry, config);

      SolveLinearSystem(geometry, config);

      WriteSensitivity(geometry, config);

      linSysSol.SetValZero();
      linSysRes.SetValZero();
    }

  } else {
    ComputeResidual(geometry, config);

    ImposeBC(geometry, config);

    SolveLinearSystem(geometry, config);

    WriteSensitivity(geometry, config);
  }
}

void CGradientSmoothingSolver::ApplyGradientSmoothingSurface(CGeometry* geometry, CNumerics* numerics,
                                                             const CConfig* config) {
  SU2_ZONE_SCOPED
  /*--- Set vector and sparse matrix to 0 ---*/
  linSysSol.SetValZero();
  linSysRes.SetValZero();
  jacobian.SetValZero();
  std::fill(visited.begin(), visited.end(), false);

  /*--- Loop over all DV markers to compute the stiffness matrix for the smoothing operator. ---*/
  for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllDV(iMarker) == YES) {
      /*--- Compute the stiffness matrix for the smoothing operator. ---*/
      ComputeSurfaceStiffMatrix(geometry, numerics, config, iMarker);

      ComputeSurfaceResidual(geometry, config, iMarker);

      if (config->GetDirichletSurfaceBound()) {
        BCSurfaceDirichlet(geometry, config, iMarker);
      }
    }
  }

  /*--- Set the matrix to identity if the current mpi rank holds no part of the DV marker. ---*/
  CompleteSurfaceStiffMatrix(geometry);

  /*--- Solve the system and write the result back. ---*/
  SolveLinearSystem(geometry, config);

  WriteSensitivity(geometry, config);
}

void CGradientSmoothingSolver::ApplyGradientSmoothingDV(CGeometry* geometry, CNumerics* numerics,
                                                        CSurfaceMovement* surfaceMovement,
                                                        CVolumetricMovement* gridMovement, CConfig* config,
                                                        su2double** gradient) {
  SU2_ZONE_SCOPED
  unsigned nDVtotal = config->GetnDVTotal();
  unsigned column, row;
  unsigned long iPoint;
  unsigned short iDim;
  vector<su2double> seedvector(nDVtotal, 0.0);
  vector<su2double> x(nDVtotal, 0.0);
  hessian.Initialize(nDVtotal);

  /*--- Reset the Jacobian to 0 ---*/
  jacobian.SetValZero();

  /*--- Record the parameterization on the AD tape. ---*/
  if (rank == MASTER_NODE) cout << " calculate the original gradient" << endl;
  RecordParameterizationJacobian(geometry, surfaceMovement, activeCoord, config);

  /*--- Calculate the original gradient. ---*/
  CalculateOriginalGradient(geometry, gridMovement, config, gradient);

  /*--- Compute the full Sobolev Hessian approximation column by column. ---*/
  if (rank == MASTER_NODE) cout << " computing the system matrix line by line" << endl;

  auto matVec = GetStiffnessMatrixVectorProduct<su2mixedfloat>(geometry, numerics, config);

  for (column = 0; column < nDVtotal; column++) {
    if (rank == MASTER_NODE) cout << "    working in column " << column << endl;

    /*--- Create a seeding vector and reset auxilliary vectors for the surface case. ---*/
    std::fill(seedvector.begin(), seedvector.end(), 0.0);
    seedvector[column] = 1.0;

    helperVecIn.SetValZero();
    helperVecOut.SetValZero();
    helperVecAux.SetValZero();

    /*--- Forward mode evaluation, i.e., matrix vector produt with the parameterization Jacobian.---*/
    ProjectDVtoMesh(geometry, seedvector, helperVecIn, activeCoord, config);

    /*--- Matrix vector product with the Laplace-Beltrami stiffness matrix. ---*/
    if (config->GetSmoothOnSurface()) {
      CSysMatrixComms::Initiate(helperVecIn, geometry, config, MpiQuantities::SOLUTION_MATRIX);
      CSysMatrixComms::Complete(helperVecIn, geometry, config, MpiQuantities::SOLUTION_MATRIX);

      matVec(helperVecIn, helperVecAux);

      /*--- Delete entries from halo cells, otherwise we get errors for parallel computations ---*/
      for (iPoint = 0; iPoint < geometry->GetnPointDomain(); iPoint++) {
        for (iDim = 0; iDim < nDim; iDim++) {
          helperVecOut(iPoint, iDim) = helperVecAux(iPoint, iDim);
        }
      }

    } else {
      /*--- Forward evaluation of the mesh deformation ---*/
      CGradientSmoothingSolverDetails::WriteVectorToGeometry<su2mixedfloat>(geometry, helperVecIn);
      gridMovement->SetVolumeDeformation(geometry, config, false, true, true);
      CGradientSmoothingSolverDetails::ReadVectorToGeometry<su2mixedfloat>(geometry, helperVecIn);

      CSysMatrixComms::Initiate(helperVecIn, geometry, config, MpiQuantities::SOLUTION_MATRIX);
      CSysMatrixComms::Complete(helperVecIn, geometry, config, MpiQuantities::SOLUTION_MATRIX);

      matVec(helperVecIn, helperVecAux);

      /*--- Only consider values inside the domain for the output of the matrix vector product ---*/
      for (iPoint = 0; iPoint < geometry->GetnPointDomain(); iPoint++) {
        for (iDim = 0; iDim < nDim; iDim++) {
          helperVecOut(iPoint, iDim) = helperVecAux(iPoint, iDim);
        }
      }

      /*--- Forward evaluation of the mesh deformation ---*/
      CGradientSmoothingSolverDetails::WriteVectorToGeometry<su2mixedfloat>(geometry, helperVecOut);
      gridMovement->SetVolumeDeformation(geometry, config, false, true, false);
      CGradientSmoothingSolverDetails::ReadVectorToGeometry<su2mixedfloat>(geometry, helperVecOut);
    }

    /*--- Reverse mode evaluation, i.e., matrix vector produt with the transposed parameterization Jacobian.---*/
    ProjectMeshToDV(geometry, helperVecOut, seedvector, activeCoord, config);

    /*--- Extract the projected direction ---*/
    for (row = 0; row < nDVtotal; row++) {
      hessian(row, column) = SU2_TYPE::GetValue(seedvector[row]);
    }
  }

  /*--- Output the complete system matrix. ---*/
  if (rank == MASTER_NODE) {
    /*--- For multizone append zone number to filename. ---*/
    string hessFilename = config->GetObjFuncHessFileName();
    if (config->GetMultizoneProblem()) {
      hessFilename = config->GetMultizoneFileName(hessFilename, config->GetiZone(), ".dat");
    }
    ofstream sysMatrix(hessFilename);
    sysMatrix.precision(config->GetOutputPrecision());

    for (row = 0; row < nDVtotal; row++) {
      for (column = 0; column < nDVtotal; column++) {
        sysMatrix << hessian(row, column);
        if (column != nDVtotal - 1) sysMatrix << ", ";
      }
      if (row != nDVtotal - 1) sysMatrix << '\n';
    }
    sysMatrix.close();
  }

  /*--- Calculate and output the treated gradient. ---*/
  hessian.Invert();
  hessian.MatVecMult(deltaP.begin(), x.begin());
  deltaP = x;

  OutputDVGradient(config);
}

void CGradientSmoothingSolver::Compute_StiffMatrix(CGeometry* geometry, CNumerics* numerics, const CConfig* config) {
  SU2_ZONE_SCOPED
  unsigned long iElem, iNode;
  unsigned int iDim, nNodes = 0, nelNodes, jNode;
  std::array<unsigned long, MAXNNODE_3D> indexNode;
  su2double valCoord, hiHj = 0.0;
  int elKind = 0;
  su2activematrix dHiDHj, jacobianBlock;

  jacobianBlock.resize(nDim, nDim) = su2double(0.0);

  /*--- Loops over all the elements ---*/

  for (iElem = 0; iElem < geometry->GetnElem(); iElem++) {
    GetElemKindAndNumNodes(geometry->elem[iElem]->GetVTKType(), elKind, nNodes);

    for (iNode = 0; iNode < nNodes; iNode++) {
      indexNode[iNode] = geometry->elem[iElem]->GetNode(iNode);

      for (iDim = 0; iDim < nDim; iDim++) {
        valCoord = GetValCoord(geometry, indexNode[iNode], iDim);
        elementContainer[GRAD_TERM][elKind]->SetRefCoord(iNode, iDim, valCoord);
      }
    }

    /*--- compute the contributions of the single elements inside the numerics container ---*/

    numerics->ComputeTangentMatrix(elementContainer[GRAD_TERM][elKind], config);

    nelNodes = elementContainer[GRAD_TERM][elKind]->GetnNodes();

    /*--- for all nodes add the contribution to the system Jacobian ---*/

    for (iNode = 0; iNode < nelNodes; iNode++) {
      for (jNode = 0; jNode < nelNodes; jNode++) {
        dHiDHj = elementContainer[GRAD_TERM][elKind]->GetDHiDHj(iNode, jNode);
        hiHj = elementContainer[GRAD_TERM][elKind]->GetHiHj(iNode, jNode);

        if (config->GetSmoothSepDim()) {
          jacobianBlock[0][0] = dHiDHj[GetCurrentDim()][GetCurrentDim()] + hiHj;
          jacobian.AddBlock(indexNode[iNode], indexNode[jNode], jacobianBlock);

        } else {
          for (iDim = 0; iDim < nDim; iDim++) {
            jacobianBlock[iDim][iDim] = dHiDHj[iDim][iDim] + hiHj;
          }
          jacobian.AddBlock(indexNode[iNode], indexNode[jNode], jacobianBlock);
        }
      }
    }
  }
}

void CGradientSmoothingSolver::ComputeSurfaceStiffMatrix(CGeometry* geometry, CNumerics* numerics,
                                                         const CConfig* config, unsigned long marker,
                                                         unsigned int nSurfDim) {
  SU2_ZONE_SCOPED
  unsigned long iElem, iPoint, iVertex, iDim, iSurfDim;
  unsigned int iNode, jNode, nNodes = 0, nelNodes;
  std::array<unsigned long, MAXNNODE_2D> indexNode;
  std::array<unsigned long, MAXNNODE_2D> indexVertex;
  int elKind = 0;
  su2double valCoord, hiHj = 0.0;
  su2activematrix dHiDHj, jacobianBlock;

  jacobianBlock.resize(nDim, nDim) = su2double(0.0);

  /*--- Loops over all the elements ---*/
  for (iElem = 0; iElem < geometry->GetnElemBound(marker); iElem++) {
    /*--- Identify the kind of boundary element ---*/
    GetElemKindAndNumNodes(geometry->bound[marker][iElem]->GetVTKType(), elKind, nNodes);

    /*--- Retrieve the boundary reference and current coordinates ---*/

    for (iNode = 0; iNode < nNodes; iNode++) {
      indexNode[iNode] = geometry->bound[marker][iElem]->GetNode(iNode);

      for (iDim = 0; iDim < nDim; iDim++) {
        valCoord = GetValCoord(geometry, indexNode[iNode], iDim);
        elementContainer[GRAD_TERM][elKind]->SetRefCoord(iNode, iDim, valCoord);
      }
    }

    /*--- We need the indices of the vertices, which are "Dual Grid Info" ---*/
    for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
      iPoint = geometry->vertex[marker][iVertex]->GetNode();
      for (iNode = 0; iNode < nNodes; iNode++) {
        if (iPoint == indexNode[iNode]) indexVertex[iNode] = iVertex;
      }
    }

    /*--- compute the contributions of the single elements inside the numerics container ---*/
    numerics->ComputeTangentMatrix(elementContainer[GRAD_TERM][elKind], config);

    nelNodes = elementContainer[GRAD_TERM][elKind]->GetnNodes();

    /*--- for all nodes add the contribution to the system Jacobian ---*/

    for (iNode = 0; iNode < nelNodes; iNode++) {
      for (jNode = 0; jNode < nelNodes; jNode++) {
        dHiDHj = elementContainer[GRAD_TERM][elKind]->GetDHiDHj(iNode, jNode);
        hiHj = elementContainer[GRAD_TERM][elKind]->GetHiHj(iNode, jNode);

        /*--- Get the calculated stiffness blocks for the current element and add them to the block.  ---*/
        for (iSurfDim = 0; iSurfDim < nSurfDim; iSurfDim++) {
          jacobianBlock[iSurfDim][iSurfDim] = dHiDHj[0][0] + hiHj;
        }
        jacobian.AddBlock(indexNode[iNode], indexNode[jNode], jacobianBlock);

        /*--- Store if we set values for a given node already ---*/
        visited[indexNode[iNode]] = true;
        visited[indexNode[jNode]] = true;
      }
    }
  }
}

void CGradientSmoothingSolver::ComputeResidual(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED
  unsigned long iElem;
  unsigned int iDim, iNode, nNodes = 0;
  int elKind = 0;
  std::array<unsigned long, MAXNNODE_3D> indexNode;
  std::array<su2double, MAXNDIM> valResidual;
  su2double weight, jacX, valCoord;

  for (iElem = 0; iElem < geometry->GetnElem(); iElem++) {
    GetElemKindAndNumNodes(geometry->elem[iElem]->GetVTKType(), elKind, nNodes);

    for (iNode = 0; iNode < nNodes; iNode++) {
      indexNode[iNode] = geometry->elem[iElem]->GetNode(iNode);

      for (iDim = 0; iDim < nDim; iDim++) {
        valCoord = GetValCoord(geometry, indexNode[iNode], iDim);
        elementContainer[GRAD_TERM][elKind]->SetRefCoord(iNode, iDim, valCoord);
      }
    }

    elementContainer[GRAD_TERM][elKind]
        ->ClearElement(); /*--- Restarts the element: avoids adding over previous results in other elements --*/
    elementContainer[GRAD_TERM][elKind]->ComputeGradLinear();
    unsigned int nGauss = elementContainer[GRAD_TERM][elKind]->GetnGaussPoints();

    for (unsigned int iGauss = 0; iGauss < nGauss; iGauss++) {
      for (iNode = 0; iNode < nNodes; iNode++) {
        indexNode[iNode] = geometry->elem[iElem]->GetNode(iNode);
      }

      weight = elementContainer[GRAD_TERM][elKind]->GetWeight(iGauss);
      jacX = elementContainer[GRAD_TERM][elKind]->GetJacRef(iGauss);

      for (unsigned int iNode = 0; iNode < nNodes; iNode++) {
        if (config->GetSmoothSepDim()) {
          valResidual[GetCurrentDim()] += weight * jacX * elementContainer[GRAD_TERM][elKind]->GetNi(iNode, iGauss) *
                                          nodes->GetSensitivity(indexNode[iNode], GetCurrentDim());
          linSysRes.AddBlock(indexNode[iNode], &valResidual[GetCurrentDim()]);
        } else {
          for (iDim = 0; iDim < nDim; iDim++) {
            valResidual[iDim] += weight * jacX * elementContainer[GRAD_TERM][elKind]->GetNi(iNode, iGauss) *
                                 nodes->GetSensitivity(indexNode[iNode], iDim);
          }
          linSysRes.AddBlock(indexNode[iNode], valResidual);
        }

        for (iDim = 0; iDim < nDim; iDim++) {
          valResidual[iDim] = 0;
        }
      }
    }
  }
}

void CGradientSmoothingSolver::ComputeSurfaceResidual(CGeometry* geometry, const CConfig* config,
                                                      unsigned long marker) {
  SU2_ZONE_SCOPED
  unsigned long iElem, iPoint, iVertex;
  unsigned int iDim, iNode, nNodes = 0;
  int elKind = 0;
  std::array<unsigned long, MAXNNODE_2D> indexNode;
  std::array<unsigned long, MAXNNODE_2D> indexVertex;

  for (iElem = 0; iElem < geometry->GetnElemBound(marker); iElem++) {
    /*--- Identify the kind of boundary element ---*/
    GetElemKindAndNumNodes(geometry->bound[marker][iElem]->GetVTKType(), elKind, nNodes);

    /*--- Retrieve the boundary reference and current coordinates ---*/
    for (iNode = 0; iNode < nNodes; iNode++) {
      indexNode[iNode] = geometry->bound[marker][iElem]->GetNode(iNode);

      for (iDim = 0; iDim < nDim; iDim++) {
        const su2double valCoord = GetValCoord(geometry, indexNode[iNode], iDim);
        elementContainer[GRAD_TERM][elKind]->SetRefCoord(iNode, iDim, valCoord);
      }
    }

    /*--- We need the indices of the vertices, which are "Dual Grid Info" ---*/
    for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
      iPoint = geometry->vertex[marker][iVertex]->GetNode();
      for (iNode = 0; iNode < nNodes; iNode++) {
        if (iPoint == indexNode[iNode]) indexVertex[iNode] = iVertex;
      }
    }

    /*--- Restarts the element: avoids adding over previous results in other elements --*/
    elementContainer[GRAD_TERM][elKind]->ClearElement();
    elementContainer[GRAD_TERM][elKind]->ComputeGradSurfaceEmbedded();
    unsigned int nGauss = elementContainer[GRAD_TERM][elKind]->GetnGaussPoints();

    for (unsigned int iGauss = 0; iGauss < nGauss; iGauss++) {
      const su2double weight = elementContainer[GRAD_TERM][elKind]->GetWeight(iGauss);
      const su2double jacX = elementContainer[GRAD_TERM][elKind]->GetJacRef(iGauss);

      for (unsigned int iNode = 0; iNode < nNodes; iNode++) {
        su2double normal[MAXNDIM] = {};
        geometry->vertex[marker][indexVertex[iNode]]->GetNormal(normal);
        const su2double norm = GeometryToolbox::Norm(nDim, normal);
        for (iDim = 0; iDim < nDim; iDim++) {
          normal[iDim] = normal[iDim] / norm;
        }
        su2double normalSens = 0;
        for (iDim = 0; iDim < nDim; iDim++) {
          normalSens += normal[iDim] * nodes->GetSensitivity(indexNode[iNode], iDim);
        }
        linSysRes(indexNode[iNode], 0) +=
            weight * jacX * elementContainer[GRAD_TERM][elKind]->GetNi(iNode, iGauss) * normalSens;
      }
    }
  }
}

void CGradientSmoothingSolver::ImposeBC(const CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED
  unsigned int iMarker;

  /*--- Get the boundary markers and iterate over them
   * This means for no specified marker we automatically impose Zero Neumann boundary conditions. ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllSobolevBC(iMarker) == YES) {
      BCDirichlet(geometry, config, iMarker);
    }
  }
}

void CGradientSmoothingSolver::BCDirichlet(const CGeometry* geometry, const CConfig* config, unsigned int marker) {
  SU2_ZONE_SCOPED
  unsigned long iPoint, iVertex;
  const su2double zeros[MAXNDIM] = {0.0};

  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    /*--- Get node index ---*/
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Enforce solution, independed from dimension since zeros vector is long enough. ---*/
    linSysSol.SetBlock(iPoint, zeros);
    linSysRes.SetBlock(iPoint, zeros);
    jacobian.EnforceSolutionAtNode(iPoint, zeros, linSysRes);
  }
}

void CGradientSmoothingSolver::BCSurfaceDirichlet(const CGeometry* geometry, const CConfig* config,
                                                  unsigned int marker) {
  SU2_ZONE_SCOPED
  unsigned long iPoint, iVertex;
  const su2double zeros[MAXNDIM] = {0.0};

  for (iVertex = 0; iVertex < geometry->nVertex[marker]; iVertex++) {
    /*--- Get node index ---*/
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    if (nodes->GetIsBoundaryPoint(iPoint)) {
      linSysSol.SetBlock(iPoint, zeros);
      linSysRes.SetBlock(iPoint, zeros);
      jacobian.EnforceSolutionAtNode(iPoint, zeros, linSysRes);
    }
  }
}

void CGradientSmoothingSolver::SolveLinearSystem(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED
  /* For MPI prescribe vector entries across the ranks before solving the system.
   * Analog to FEA solver this is only done for the solution */
  CSysMatrixComms::Initiate(linSysSol, geometry, config);
  CSysMatrixComms::Complete(linSysSol, geometry, config);

  /*--- elimination shedule ---*/
  SetVertexEliminationSchedule(geometry, config);

  SU2_OMP_PARALLEL {
    auto iter = system.Solve(jacobian, linSysRes, linSysSol, geometry, config);

    SU2_OMP_MASTER {
      SetIterLinSolver(iter);
      SetResLinSolver(system.GetResidual());
    }
    END_SU2_OMP_MASTER
  }
  END_SU2_OMP_PARALLEL
}

template <typename Scalar>
CSysMatrixVectorProduct<Scalar> CGradientSmoothingSolver::GetStiffnessMatrixVectorProduct(CGeometry* geometry,
                                                                                          CNumerics* numerics,
                                                                                          const CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Compute the sparse stiffness matrix ---*/
  if (config->GetSmoothOnSurface()) {
    for (unsigned int iMarker = 0; iMarker < config->GetnMarkerCfgFile(); iMarker++) {
      if (config->GetMarkerAllDV(iMarker) == YES) {
        ComputeSurfaceStiffMatrix(geometry, numerics, config, iMarker, nDim);
      }
    }
    CompleteSurfaceStiffMatrix(geometry);
  } else {
    Compute_StiffMatrix(geometry, numerics, config);
  }

  return CSysMatrixVectorProduct<Scalar>(jacobian, geometry, config);
}

void CGradientSmoothingSolver::CalculateOriginalGradient(CGeometry* geometry, CVolumetricMovement* gridMovement,
                                                         CConfig* config, su2double** gradient) {
  SU2_ZONE_SCOPED

  unsigned int iDV, iDVValue, iDVIndex;

  if (rank == MASTER_NODE) cout << endl << "Calculating the original DV gradient." << endl;

  WriteSensToGeometry(geometry);

  gridMovement->SetVolumeDeformation(geometry, config, false, true);

  CGradientSmoothingSolverDetails::ReadVectorToGeometry<su2mixedfloat>(geometry, helperVecOut);

  ProjectMeshToDV(geometry, helperVecOut, deltaP, activeCoord, config);

  OutputDVGradient(config, "orig_grad.dat");

  iDVIndex = 0;
  for (iDV = 0; iDV < config->GetnDV(); iDV++) {
    for (iDVValue = 0; iDVValue < config->GetnDVValue(iDV); iDVValue++) {
      gradient[iDV][iDVValue] = deltaP[iDVIndex];
      iDVIndex++;
    }
  }
}

void CGradientSmoothingSolver::RecordTapeAndCalculateOriginalGradient(CGeometry* geometry,
                                                                      CSurfaceMovement* surfaceMovement,
                                                                      CVolumetricMovement* gridMovement,
                                                                      CConfig* config, su2double** gradient) {
  SU2_ZONE_SCOPED

  /*--- Record the parameterization on the AD tape. ---*/
  if (rank == MASTER_NODE) cout << " calculate the original gradient" << endl;
  RecordParameterizationJacobian(geometry, surfaceMovement, activeCoord, config);

  /*--- Calculate the original gradient. ---*/
  CalculateOriginalGradient(geometry, gridMovement, config, gradient);
}

void CGradientSmoothingSolver::OutputDVGradient(const CConfig* config, string outFile) {
  SU2_ZONE_SCOPED
  unsigned iDV;
  if (rank == MASTER_NODE) {
    /*--- For multizone append zone number to filename. ---*/
    if (config->GetMultizoneProblem()) {
      outFile = config->GetMultizoneFileName(outFile, config->GetiZone(), ".dat");
    }
    ofstream valDeltaP(outFile);
    valDeltaP.precision(config->GetOutputPrecision());

    for (iDV = 0; iDV < deltaP.size(); iDV++) {
      valDeltaP << deltaP[iDV] << ",";
    }
    valDeltaP.close();
  }
}

void CGradientSmoothingSolver::RecordParameterizationJacobian(CGeometry* geometry, CSurfaceMovement* surfaceMovement,
                                                              CSysVector<su2double>& registeredCoord, CConfig* config) {
  SU2_ZONE_SCOPED

  unsigned int nDim, nMarker, nDV, nDVValue, nPoint, nVertex;
  unsigned int iDV, iDVValue, iMarker, iPoint, iVertex, iDim;
  su2double* varCoord;

  /*--- get information from config ---*/
  nMarker = config->GetnMarkerAll();
  nDim = geometry->GetnDim();
  nPoint = geometry->GetnPoint();
  nDV = config->GetnDV();

  /*--- Start recording of operations ---*/

  AD::Reset();

  AD::StartRecording();

  /*--- Register design variables as input and set them to zero,
   * since we want to have the derivative at alpha = 0, i.e. for the current design. ---*/

  for (iDV = 0; iDV < nDV; iDV++) {
    nDVValue = config->GetnDVValue(iDV);
    for (iDVValue = 0; iDVValue < nDVValue; iDVValue++) {
      /*--- Initilization of su2double with 0.0 resets the existing AD index. ---*/
      config->SetDVValue(iDV, iDVValue, 0.0);
      AD::RegisterInput(config->GetDVValue(iDV, iDVValue));
    }
  }

  /*--- Call the surface deformation routine ---*/
  surfaceMovement->SetSurfaceDeformation(geometry, config);

  /*--- Register Outputs --- */
  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    if (config->GetMarkerAllDV(iMarker) == YES) {
      nVertex = geometry->nVertex[iMarker];
      for (iVertex = 0; iVertex < nVertex; iVertex++) {
        varCoord = geometry->vertex[iMarker][iVertex]->GetVarCoord();
        for (iDim = 0; iDim < nDim; iDim++) {
          iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
          registeredCoord(iPoint, iDim) = varCoord[iDim];
        }
      }
    }
  }
  for (iPoint = 0; iPoint < nPoint; iPoint++) {
    for (iDim = 0; iDim < nDim; iDim++) {
      AD::RegisterOutput(registeredCoord(iPoint, iDim));
    }
  }

  /*--- Stop the recording --- */
  AD::StopRecording();
}

void CGradientSmoothingSolver::ProjectDVtoMesh(CGeometry* geometry, std::vector<su2double>& seeding,
                                               CSysVector<su2mixedfloat>& result,
                                               CSysVector<su2double>& registeredCoord, CConfig* config) {
  SU2_ZONE_SCOPED

  unsigned int nDim, nMarker, nDV, nDVValue, nVertex;
  unsigned int iDV, iDVValue, iDVIndex, iMarker, iVertex, iPoint, iDim;

  /*--- get information from config ---*/
  nMarker = config->GetnMarkerAll();
  nDim = geometry->GetnDim();
  nDV = config->GetnDV();

  /*--- Seeding for the DV. --*/
  iDVIndex = 0;
  for (iDV = 0; iDV < nDV; iDV++) {
    nDVValue = config->GetnDVValue(iDV);
    for (iDVValue = 0; iDVValue < nDVValue; iDVValue++) {
      SU2_TYPE::SetDerivative(config->GetDVValue(iDV, iDVValue), SU2_TYPE::GetValue(seeding[iDVIndex]));
      iDVIndex++;
    }
  }

  AD::ComputeAdjointForward();

  /*--- Extract sensitivities ---*/
  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    if (config->GetMarkerAllDV(iMarker) == YES) {
      nVertex = geometry->nVertex[iMarker];
      for (iVertex = 0; iVertex < nVertex; iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
        for (iDim = 0; iDim < nDim; iDim++) {
          result(iPoint, iDim) = SU2_TYPE::GetDerivative(registeredCoord(iPoint, iDim));
        }
      }
    }
  }

  AD::ClearAdjoints();
}

void CGradientSmoothingSolver::ProjectMeshToDV(CGeometry* geometry, CSysVector<su2mixedfloat>& sensitivity,
                                               std::vector<su2double>& output, CSysVector<su2double>& registeredCoord,
                                               CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- adjoint surface deformation ---*/

  unsigned int nDim, nMarker, nDV, nDVValue, nVertex;
  unsigned int iDV, iDVValue, iDVIndex, iPoint, iDim, iMarker, iVertex;
  su2double myGradient, localGradient;

  // get some numbers from config
  nMarker = config->GetnMarkerAll();
  nDim = geometry->GetnDim();
  nDV = config->GetnDV();

  /*--- Set the seeding appropriately ---*/
  for (iMarker = 0; iMarker < nMarker; iMarker++) {
    if (config->GetMarkerAllDV(iMarker) == YES) {
      nVertex = geometry->nVertex[iMarker];
      for (iVertex = 0; iVertex < nVertex; iVertex++) {
        iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
        for (iDim = 0; iDim < nDim; iDim++) {
          SU2_TYPE::SetDerivative(registeredCoord(iPoint, iDim), SU2_TYPE::GetValue(sensitivity(iPoint, iDim)));
        }
      }
    }
  }

  /*--- Compute derivatives and extract the gradient ---*/
  AD::ComputeAdjoint();

  iDVIndex = 0;
  for (iDV = 0; iDV < nDV; iDV++) {
    nDVValue = config->GetnDVValue(iDV);
    for (iDVValue = 0; iDVValue < nDVValue; iDVValue++) {
      myGradient = SU2_TYPE::GetDerivative(config->GetDVValue(iDV, iDVValue));

      SU2_MPI::Allreduce(&myGradient, &localGradient, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

      output[iDVIndex] = localGradient;
      iDVIndex++;
    }
  }

  AD::ClearAdjoints();
}

void CGradientSmoothingSolver::WriteSensToGeometry(CGeometry* geometry) const {
  SU2_ZONE_SCOPED
  unsigned long iPoint;
  unsigned int iDim;
  for (iPoint = 0; iPoint < nPoint; iPoint++) {
    for (iDim = 0; iDim < nDim; iDim++) {
      geometry->SetSensitivity(iPoint, iDim, nodes->GetSensitivity(iPoint, iDim));
    }
  }
}

void CGradientSmoothingSolver::ReadSensFromGeometry(const CGeometry* geometry) {
  SU2_ZONE_SCOPED
  unsigned long iPoint;
  unsigned int iDim;
  for (iPoint = 0; iPoint < nPoint; iPoint++) {
    for (iDim = 0; iDim < nDim; iDim++) {
      nodes->SetSensitivity(iPoint, iDim, geometry->GetSensitivity(iPoint, iDim));
    }
  }
}

void CGradientSmoothingSolver::WriteSensitivity(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  unsigned int iDim;
  su2double normal[MAXNDIM];

  /*--- Split between surface and volume first. ---*/
  if (config->GetSmoothOnSurface()) {
    /*--- Write back values for all design boundaries in the surface case. ---*/
    for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if (config->GetMarkerAllDV(iMarker) == YES) {
        for (unsigned long iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
          const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
          geometry->vertex[iMarker][iVertex]->GetNormal(normal);
          const auto norm = GeometryToolbox::Norm(nDim, normal);
          for (iDim = 0; iDim < nDim; iDim++) {
            normal[iDim] = normal[iDim] / norm;
            nodes->SetSensitivity(iPoint, iDim, normal[iDim] * linSysSol[iPoint]);
          }
        }
      }
    }
  } else {
    if (config->GetSmoothSepDim()) {
      for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
        nodes->SetSensitivity(iPoint, GetCurrentDim(), linSysSol[iPoint]);
      }
    } else {
      for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
        for (iDim = 0; iDim < nDim; iDim++) {
          nodes->SetSensitivity(iPoint, iDim, linSysSol(iPoint, iDim));
        }
      }
    }
  }
}

void CGradientSmoothingSolver::SetVertexEliminationSchedule(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED
  /*--- Store global point indices of essential BC markers. ---*/
  vector<unsigned long> myPoints;

  /*--- get global indexes of Dirichlet boundaries ---*/

  if (config->GetSmoothOnSurface()) {
    /*--- Surface case:
     * Fix design boundary border if Dirichlet condition is set for the DV marker
     * and the current rank holds part of it. ---*/
    for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if (config->GetMarkerAllDV(iMarker) == YES && config->GetDirichletSurfaceBound()) {
        for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; iVertex++) {
          /*--- Get node index ---*/
          const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
          if (nodes->GetIsBoundaryPoint(iPoint)) {
            myPoints.push_back(geometry->nodes->GetGlobalIndex(iPoint));
          }
        }
      }
    }

  } else {
    /*--- Volume case:
     * All boundaries where Dirichlet conditions are set. ---*/
    vector<unsigned short> markers;
    for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      if (config->GetMarkerAllSobolevBC(iMarker) == YES) {
        markers.push_back(iMarker);
      }
    }
    for (auto iMarker : markers) {
      for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; iVertex++) {
        auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
        myPoints.push_back(geometry->nodes->GetGlobalIndex(iPoint));
      }
    }
  }

  CommunicateExtraEliminationVertices(geometry, myPoints);

  /*--- eliminate the extra vertices ---*/
  for (auto iPoint : extraVerticesToEliminate) {
    jacobian.EnforceSolutionAtNode(iPoint, linSysSol.GetBlock(iPoint), linSysRes);
  }
}

void CGradientSmoothingSolver::CompleteSurfaceStiffMatrix(const CGeometry* geometry) {
  SU2_ZONE_SCOPED

  /*--- Assembling the stiffness matrix on the design surface means the Jacobian is the identity for nodes inside the
   * domain. ---*/
  for (unsigned long iPoint = 0ul; iPoint < geometry->GetnPointDomain(); iPoint++) {
    if (!visited[iPoint]) {
      jacobian.AddVal2Diag(iPoint, 1.0);
    }
  }
}
