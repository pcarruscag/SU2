/*!
 * \file CSolver.cpp
 * \brief Main subroutines for CSolver class.
 * \author F. Palacios, T. Economon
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


#include "../../include/solvers/CSolver.hpp"

#include <limits>

#include "../../include/gradients/computeGradientsGreenGauss.hpp"
#include "../../include/gradients/computeGradientsLeastSquares.hpp"
#include "../../include/limiters/computeLimiters.hpp"
#include "../../../Common/include/toolboxes/MMS/CIncTGVSolution.hpp"
#include "../../../Common/include/toolboxes/MMS/CInviscidVortexSolution.hpp"
#include "../../../Common/include/toolboxes/MMS/CMMSIncEulerSolution.hpp"
#include "../../../Common/include/toolboxes/MMS/CMMSIncNSSolution.hpp"
#include "../../../Common/include/toolboxes/MMS/CMMSNSTwoHalfCirclesSolution.hpp"
#include "../../../Common/include/toolboxes/MMS/CMMSNSTwoHalfSpheresSolution.hpp"
#include "../../../Common/include/toolboxes/MMS/CMMSNSUnitQuadSolution.hpp"
#include "../../../Common/include/toolboxes/MMS/CMMSNSUnitQuadSolutionWallBC.hpp"
#include "../../../Common/include/toolboxes/MMS/CNSUnitQuadSolution.hpp"
#include "../../../Common/include/toolboxes/MMS/CRinglebSolution.hpp"
#include "../../../Common/include/toolboxes/MMS/CTGVSolution.hpp"
#include "../../../Common/include/toolboxes/MMS/CUserDefinedSolution.hpp"
#include "../../../Common/include/toolboxes/printing_toolbox.hpp"
#include "../../../Common/include/toolboxes/C1DInterpolation.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../../Common/include/toolboxes/CLinearPartitioner.hpp"
#include "../../../Common/include/adt/CADTPointsOnlyClass.hpp"
#include "../../include/CMarkerProfileReaderFVM.hpp"


CSolver::CSolver(LinearSolverMode linearSolverMode) : system(linearSolverMode) {
  SU2_ZONE_SCOPED

  rank = SU2_MPI::GetRank();
  size = SU2_MPI::GetSize();

  adjoint = false;

  /*--- Set the multigrid level to the finest grid. This can be
        overwritten in the constructors of the derived classes. ---*/
  mgLevel = MESH_0;

  /*--- Array initialization ---*/

  outputHeadingNames = nullptr;
  residual           = nullptr;
  residualI         = nullptr;
  residualJ         = nullptr;
  solution           = nullptr;
  solutionI         = nullptr;
  solutionJ         = nullptr;
  auxVector             = nullptr;
  vectorI           = nullptr;
  vectorJ           = nullptr;
  resConv           = nullptr;
  resVisc           = nullptr;
  resSour           = nullptr;
  resConvI         = nullptr;
  resViscI         = nullptr;
  resConvJ         = nullptr;
  resViscJ         = nullptr;
  jacobianI         = nullptr;
  jacobianJ         = nullptr;
  jacobianIi        = nullptr;
  jacobianIj        = nullptr;
  jacobianJi        = nullptr;
  jacobianJj        = nullptr;
  baseNodes         = nullptr;
  nOutputVariables   = 0;
  resLinSolver       = EPS;

  /*--- Variable initialization to avoid valgrid warnings when not used. ---*/

  iterLinSolver = 0;

  /*--- Initialize pointer for any verification solution. ---*/
  verificationSolution  = nullptr;

  /*--- Flags for the periodic BC communications. ---*/

  rotatePeriodic   = false;
  implicitPeriodic = false;

  /*--- Containers to store the markers. ---*/
  nMarker = 0;

  /*--- Flags for the dynamic grid (rigid movement or unsteady deformation). ---*/
  dynamicGrid = false;

  /*--- Auxiliary data needed for CFL adaption. ---*/

  oldFunc = 0;
  newFunc = 0;
  nonLinResCounter = 0;

  nPrimVarGrad = 0;
  nPrimVar     = 0;

}

CSolver::~CSolver() {
  SU2_ZONE_SCOPED

  unsigned short iVar;

  /*--- Public variables, may be accessible outside ---*/

  delete [] outputHeadingNames;

  /*--- Private ---*/

  delete [] residual;
  delete [] residualI;
  delete [] residualJ;
  delete [] solution;
  delete [] solutionI;
  delete [] solutionJ;
  delete [] auxVector;
  delete [] vectorI;
  delete [] vectorJ;
  delete [] resConv;
  delete [] resVisc;
  delete [] resSour;
  delete [] resConvI;
  delete [] resConvJ;
  delete [] resViscI;
  delete [] resViscJ;

  if (jacobianI != nullptr) {
    for (iVar = 0; iVar < nVar; iVar++)
      delete [] jacobianI[iVar];
    delete [] jacobianI;
  }

  if (jacobianJ != nullptr) {
    for (iVar = 0; iVar < nVar; iVar++)
      delete [] jacobianJ[iVar];
    delete [] jacobianJ;
  }

  if (jacobianIi != nullptr) {
    for (iVar = 0; iVar < nVar; iVar++)
      delete [] jacobianIi[iVar];
    delete [] jacobianIi;
  }

  if (jacobianIj != nullptr) {
    for (iVar = 0; iVar < nVar; iVar++)
      delete [] jacobianIj[iVar];
    delete [] jacobianIj;
  }

  if (jacobianJi != nullptr) {
    for (iVar = 0; iVar < nVar; iVar++)
      delete [] jacobianJi[iVar];
    delete [] jacobianJi;
  }

  if (jacobianJj != nullptr) {
    for (iVar = 0; iVar < nVar; iVar++)
      delete [] jacobianJj[iVar];
    delete [] jacobianJj;
  }

  restartVars = decltype(restartVars){};
  restartData = decltype(restartData){};

  delete verificationSolution;
}

void CSolver::GetPeriodicCommCountAndType(const CConfig* config,
                                          unsigned short commType,
                                          unsigned short &countPerPoint,
                                          CommType &mpiType,
                                          unsigned short &icount,
                                          unsigned short &jcount) const {
  SU2_ZONE_SCOPED
  switch (commType) {
    case PERIODIC_VOLUME:
      countPerPoint  = 1;
      mpiType         = CommType::DOUBLE;
      break;
    case PERIODIC_NEIGHBORS:
      countPerPoint  = 1;
      mpiType         = CommType::UNSIGNED_SHORT;
      break;
    case PERIODIC_RESIDUAL:
      countPerPoint  = nVar + nVar*nVar + 1;
      mpiType         = CommType::DOUBLE;
      break;
    case PERIODIC_IMPLICIT:
      countPerPoint  = nVar;
      mpiType         = CommType::DOUBLE;
      break;
    case PERIODIC_LAPLACIAN:
      countPerPoint  = nVar;
      mpiType         = CommType::DOUBLE;
      break;
    case PERIODIC_MAX_EIG:
      countPerPoint  = 1;
      mpiType         = CommType::DOUBLE;
      break;
    case PERIODIC_SENSOR:
      countPerPoint  = 2;
      mpiType         = CommType::DOUBLE;
      break;
    case PERIODIC_SOL_GG:
    case PERIODIC_SOL_GG_R:
      countPerPoint  = nVar*nDim;
      mpiType         = CommType::DOUBLE;
      icount           = nVar;
      jcount           = nDim;
      break;
    case PERIODIC_PRIM_GG:
    case PERIODIC_PRIM_GG_R:
      countPerPoint  = nPrimVarGrad*nDim;
      mpiType         = CommType::DOUBLE;
      icount           = nPrimVarGrad;
      jcount           = nDim;
      break;
    case PERIODIC_SOL_LS:
    case PERIODIC_SOL_ULS:
    case PERIODIC_SOL_LS_R:
    case PERIODIC_SOL_ULS_R:
      countPerPoint  = nDim*nDim + nVar*nDim;
      mpiType         = CommType::DOUBLE;
      icount           = nVar;
      jcount           = nDim;
      break;
    case PERIODIC_PRIM_LS:
    case PERIODIC_PRIM_ULS:
    case PERIODIC_PRIM_LS_R:
    case PERIODIC_PRIM_ULS_R:
      countPerPoint  = nDim*nDim + nPrimVarGrad*nDim;
      mpiType         = CommType::DOUBLE;
      icount           = nPrimVarGrad;
      jcount           = nDim;
      break;
    case PERIODIC_LIM_PRIM_1:
      /*--- Min and max of the solution, min and max of the reconstruction increments. ---*/
      countPerPoint  = nPrimVarGrad * (HasPeriodicRotation(*config) ? 4 : 2);
      mpiType         = CommType::DOUBLE;
      icount           = nPrimVarGrad;
      break;
    case PERIODIC_LIM_PRIM_2:
      countPerPoint  = nPrimVarGrad;
      mpiType         = CommType::DOUBLE;
      icount           = nPrimVarGrad;
      break;
    case PERIODIC_LIM_SOL_1:
      countPerPoint  = nVar*2;
      mpiType         = CommType::DOUBLE;
      icount           = nVar;
      break;
    case PERIODIC_LIM_SOL_2:
      countPerPoint  = nVar;
      mpiType         = CommType::DOUBLE;
      icount           = nVar;
      break;
    default:
      SU2_MPI::Error("Unrecognized quantity for periodic communication.",
                     CURRENT_FUNCTION);
      break;
  }
}

namespace PeriodicCommHelpers {
  CVectorOfMatrix& SelectGradient(CVariable* nodes, unsigned short commType) {
    switch(commType) {
      case PERIODIC_PRIM_GG:
      case PERIODIC_PRIM_LS:
      case PERIODIC_PRIM_ULS:
        return nodes->GetGradientPrimitive();
        break;
      case PERIODIC_SOL_GG:
      case PERIODIC_SOL_LS:
      case PERIODIC_SOL_ULS:
        return nodes->GetGradient();
        break;
      default:
        return nodes->GetGradientReconstruction();
        break;
    }
  }

  const su2activematrix& SelectField(CVariable* nodes, unsigned short commType) {
    switch(commType) {
      case PERIODIC_PRIM_GG:
      case PERIODIC_PRIM_LS:
      case PERIODIC_PRIM_ULS:
      case PERIODIC_PRIM_GG_R:
      case PERIODIC_PRIM_LS_R:
      case PERIODIC_PRIM_ULS_R:
      case PERIODIC_LIM_PRIM_1:
      case PERIODIC_LIM_PRIM_2:
        return nodes->GetPrimitive();
        break;
      default:
        return nodes->GetSolution();
        break;
    }
  }

  su2activematrix& SelectLimiter(CVariable* nodes, unsigned short commType) {
    switch(commType) {
      case PERIODIC_LIM_PRIM_1:
      case PERIODIC_LIM_PRIM_2:
        return nodes->GetLimiterPrimitive();
        break;
      default:
        return nodes->GetLimiter();
        break;
    }
  }
}

bool CSolver::HasPeriodicRotation(const CConfig& config) const {
  if (!rotatePeriodic) return false;
  // Use the global marker configuration so every MPI rank selects the same packet size.
  for (auto iMarker = 0u; iMarker < config.GetnMarkerPeriodic(); ++iMarker) {
    if (GeometryToolbox::HasRotation(config.GetPeriodicRotAngles(config.GetMarkerPerBound(iMarker)))) return true;
  }
  return false;
}

su2activematrix* CSolver::GetPeriodicProjections(const CGeometry& geometry, const CConfig& config) {

  if (!HasPeriodicRotation(config)) return nullptr;

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS
  {
    if (periodicProj.empty() && geometry.nPeriodicRecv > 0) {
      for (auto iRecv = 0; iRecv < geometry.nPointPeriodicRecv[geometry.nPeriodicRecv]; ++iRecv)
        periodicProjIndex.emplace(geometry.localPointPeriodicRecv[iRecv], periodicProjIndex.size());
      periodicProj.resize(periodicProjIndex.size(), 2*nPrimVarGrad);
    }
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  return &periodicProj;
}

void CSolver::InitiatePeriodicComms(CGeometry *geometry,
                                    const CConfig *config,
                                    unsigned short periodicIndex,
                                    unsigned short commType) {
  SU2_ZONE_SCOPED

  /*--- Check for dummy communication. ---*/

  if (commType == PERIODIC_NONE) return;

  if (rotatePeriodic && config->GetNEMOProblem()) {
    SU2_MPI::Error("The NEMO solvers do not support rotational periodicity yet.", CURRENT_FUNCTION);
  }

  /*--- Local variables ---*/

  bool boundaryI, boundaryJ;
  bool weighted = true;

  unsigned short iVar, jVar, iDim;
  unsigned short nNeighbor       = 0;
  unsigned short countPerPoint = 0;
  CommType mpiType{};
  unsigned short icount          = nVar;
  unsigned short jcount          = nVar;

  int iMessage, iSend, nSend;

  unsigned long iPoint, msgOffset, bufOffset, iPeriodic;

  auto *diff      = new su2double[nVar];
  auto *undLapl  = new su2double[nVar];
  auto *Sol_Min   = new su2double[std::max(nVar, nPrimVarGrad)];
  auto *Sol_Max   = new su2double[std::max(nVar, nPrimVarGrad)];
  auto *rotPrimI = new su2double[std::max(nVar, nPrimVar)];
  auto *rotPrim_j = new su2double[std::max(nVar, nPrimVar)];

  su2double sensorI = 0.0, sensorJ = 0.0, pressureI, pressureJ;
  const su2double *coordI, *coordJ;
  su2double r11, r12, r13, r22, r23A, r23B, r33, weight;
  const su2double *center, *angles, *trans;
  su2double rotMatrix2D[2][2] = {{1.0,0.0},{0.0,1.0}};
  su2double rotMatrix3D[3][3] = {{1.0,0.0,0.0},{0.0,1.0,0.0},{0.0,0.0,1.0}};
  su2double rotCoordI[3] = {0.0}, rotCoordJ[3] = {0.0};
  su2double translation[3] = {0.0}, distance[3] = {0.0};
  const su2double zeros[3] = {0.0};
  su2activematrix cvector;

  auto Rotate = [&](const su2double* origin, const su2double* direction, su2double* rotated) {
    if(nDim==2) GeometryToolbox::Rotate(rotMatrix2D, origin, direction, rotated);
    else GeometryToolbox::Rotate(rotMatrix3D, origin, direction, rotated);
  };

  /*--- Rotates, in place, the range [vMin, vMax] of each component of a vector: each term
   of the product with the rotation matrix takes its smallest and its largest value. ---*/
  auto rotateBox = [&](su2double* vMin, su2double* vMax) {
    if (nDim == 2) GeometryToolbox::RotateBox(rotMatrix2D, vMin, vMax);
    else GeometryToolbox::RotateBox(rotMatrix3D, vMin, vMax);
  };

  string markerTag;

  /*--- Set the size of the data packet and type depending on quantity. ---*/

  GetPeriodicCommCountAndType(config, commType, countPerPoint, mpiType, icount, jcount);

  /*--- Allocate buffers for matrices that need rotation. ---*/

  su2activematrix jacBlock(icount,jcount);
  su2activematrix rotBlock(icount,jcount);

  /*--- Check to make sure we have created a large enough buffer
   for these comms during preprocessing. It will be reallocated whenever
   we find a larger count per point than currently exists. After the
   first cycle of comms, this should be inactive. ---*/

  geometry->AllocatePeriodicComms(countPerPoint);

  /*--- Set some local pointers to make access simpler. ---*/

  su2double *bufDSend = geometry->bufDPeriodicSend;

  unsigned short *bufSSend = geometry->bufSPeriodicSend;

  /*--- Handle the different types of gradient and limiter. ---*/

  auto& gradient = PeriodicCommHelpers::SelectGradient(baseNodes, commType);
  auto& limiter = PeriodicCommHelpers::SelectLimiter(baseNodes, commType);
  auto& field = PeriodicCommHelpers::SelectField(baseNodes, commType);

  /*--- Updates the range [Sol_Min, Sol_Max] of each variable with the values of a neighbor,
   the velocity of the neighbor (variables 1 to nDim) is rotated first if requested. ---*/
  auto updateMinMax = [&](const su2double* values, bool rotateVelocity) {
    if (rotateVelocity) {
      for (auto iField = 0u; iField < icount; iField++) rotPrim_j[iField] = values[iField];
      Rotate(zeros, &values[1], &rotPrim_j[1]);
      values = rotPrim_j;
    }
    for (auto iField = 0u; iField < icount; iField++) {
      Sol_Min[iField] = min(Sol_Min[iField], values[iField]);
      Sol_Max[iField] = max(Sol_Max[iField], values[iField]);
    }
  };

  /*--- Reconstruction increments of all variables from a point to the middle
   of the edge to one of its neighbors, computed as in computeLimiters_impl. ---*/
  auto reconstructionIncrements = [&](unsigned long pointI, unsigned long pointJ, su2double* increments) {
    const su2double kappa = config->GetMUSCLKappaFlow();
    const auto* capCoordI = geometry->nodes->GetCoord(pointI);
    const auto* capCoordJ = geometry->nodes->GetCoord(pointJ);

    su2double distIj[3] = {0.0};
    for (auto iCoordinate = 0u; iCoordinate < nDim; ++iCoordinate)
      distIj[iCoordinate] = 0.5 * (capCoordJ[iCoordinate] - capCoordI[iCoordinate]);

    for (auto iField = 0u; iField < icount; iField++) {
      increments[iField] = LimiterHelpers<>::ReconstructionIncrement(nDim, distIj,
                           gradient[pointI][iField], field(pointI, iField), field(pointJ, iField), kappa);
    }
  };

  /*--- Load the specified quantity from the solver into the generic
   communication buffer in the geometry class. ---*/

  if (geometry->nPeriodicSend > 0) {

    /*--- Post all non-blocking recvs first before sends. ---*/

    geometry->PostPeriodicRecvs(geometry, config, mpiType, countPerPoint);

    for (iMessage = 0; iMessage < geometry->nPeriodicSend; iMessage++) {

      /*--- Get the offset in the buffer for the start of this message. ---*/

      msgOffset = geometry->nPointPeriodicSend[iMessage];

      /*--- Get the number of periodic points we need to
       communicate on the current periodic marker. ---*/

      nSend = (geometry->nPointPeriodicSend[iMessage+1] -
               geometry->nPointPeriodicSend[iMessage]);

      SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
      for (iSend = 0; iSend < nSend; iSend++) {

        /*--- Get the local index for this communicated data. We need
         both the node and periodic face index (for rotations). ---*/

        iPoint    = geometry->localPointPeriodicSend[msgOffset  + iSend];
        iPeriodic = geometry->localMarkerPeriodicSend[msgOffset + iSend];

        /*--- Retrieve the supplied periodic information. ---*/

        markerTag = config->GetMarkerAllTagBound(iPeriodic);
        center     = config->GetPeriodicRotCenter(markerTag);
        angles     = config->GetPeriodicRotAngles(markerTag);
        trans      = config->GetPeriodicTranslation(markerTag);

        /*--- Store (center+trans) as it is constant and will be added. ---*/

        translation[0] = center[0] + trans[0];
        translation[1] = center[1] + trans[1];
        translation[2] = center[2] + trans[2];

        /*--- Store angles separately for clarity. Compute sines/cosines. ---*/

        su2double theta = angles[0];
        su2double phi = angles[1];
        su2double psi = angles[2];

        /*--- Compute the rotation matrix. Note that the implicit
         ordering is rotation about the x-axis, y-axis, then z-axis. ---*/

        if (nDim==2) {
          GeometryToolbox::RotationMatrix(psi, rotMatrix2D);
        } else {
          GeometryToolbox::RotationMatrix(theta, phi, psi, rotMatrix3D);
        }

        /*--- Whether the vector components of the solution are rotated for this marker. ---*/

        const bool rotation = rotatePeriodic && GeometryToolbox::HasRotation(angles);

        /*--- Compute the offset in the recv buffer for this point. ---*/

        bufOffset = (msgOffset + iSend)*countPerPoint;

        /*--- Load the send buffers depending on the particular value
         that has been requested for communication. ---*/

        switch (commType) {

          case PERIODIC_VOLUME:

            /*--- Load the volume of the current periodic CV so that
             we can accumulate the total control volume size on all
             periodic faces. ---*/

            bufDSend[bufOffset] = geometry->nodes->GetVolume(iPoint) +
            geometry->nodes->GetPeriodicVolume(iPoint);

            break;

          case PERIODIC_NEIGHBORS:

            nNeighbor = 0;
            for (auto jPoint : geometry->nodes->GetPoints(iPoint)) {

              /*--- Check if this neighbor lies on the periodic face so
               that we avoid double counting neighbors on both sides. If
               not, increment the count of neighbors for the donor. ---*/

              if (!geometry->nodes->GetPeriodicBoundary(jPoint))
                nNeighbor++;
            }

            /*--- Store the number of neighbors in bufffer. ---*/

            bufSSend[bufOffset] = nNeighbor;

            break;

          case PERIODIC_RESIDUAL:

            /*--- Communicate the residual from our partial control
             volume to the other side of the periodic face. ---*/

            for (iVar = 0; iVar < nVar; iVar++) {
              bufDSend[bufOffset+iVar] = linSysRes(iPoint, iVar);
            }

            /*--- Rotate the momentum components of the residual array. ---*/

            if (rotatePeriodic) {
              Rotate(zeros, &linSysRes(iPoint,1), &bufDSend[bufOffset+1]);
            }
            bufOffset += nVar;

            /*--- Load the time step for the current point. ---*/

            bufDSend[bufOffset] = baseNodes->GetDeltaTime(iPoint);
            bufOffset++;

            /*--- For implicit calculations, we will communicate the
             contributions to the Jacobian block diagonal, i.e., the
             impact of the point upon itself, J_ii. ---*/

            if (implicitPeriodic) {

              const auto block = jacobian.GetBlockView(iPoint, iPoint);

              for (iVar = 0; iVar < nVar; iVar++) {
                for (jVar = 0; jVar < nVar; jVar++) {
                  jacBlock[iVar][jVar] = block(iVar, jVar);
                }
              }

              /*--- Rotate the momentum rows and columns of the Jacobian, the residual of the
               periodic match is Q*R(Q^T*U), so its Jacobian is Q*J*Q^T. First the rows. ---*/

              if (rotatePeriodic) {
                for (iVar = 0; iVar < nVar; iVar++) {
                  if (nDim == 2) {
                    jacBlock[1][iVar] = rotMatrix2D[0][0]*block(1, iVar) + rotMatrix2D[0][1]*block(2, iVar);
                    jacBlock[2][iVar] = rotMatrix2D[1][0]*block(1, iVar) + rotMatrix2D[1][1]*block(2, iVar);
                  } else {
                    jacBlock[1][iVar] = rotMatrix3D[0][0]*block(1, iVar) + rotMatrix3D[0][1]*block(2, iVar) +
                                        rotMatrix3D[0][2]*block(3, iVar);
                    jacBlock[2][iVar] = rotMatrix3D[1][0]*block(1, iVar) + rotMatrix3D[1][1]*block(2, iVar) +
                                        rotMatrix3D[1][2]*block(3, iVar);
                    jacBlock[3][iVar] = rotMatrix3D[2][0]*block(1, iVar) + rotMatrix3D[2][1]*block(2, iVar) +
                                        rotMatrix3D[2][2]*block(3, iVar);
                  }
                }

                /*--- Then the columns, i.e. the momentum part of each row. ---*/

                for (auto iRow = 0u; iRow < nVar; iRow++) {
                  su2double rotated[3] = {0.0};
                  Rotate(zeros, &jacBlock[iRow][1], rotated);
                  for (auto jDim = 0u; jDim < nDim; jDim++) jacBlock[iRow][1+jDim] = rotated[jDim];
                }
              }

              /*--- Load the Jacobian terms into the buffer for sending. ---*/

              for (iVar = 0; iVar < nVar; iVar++) {
                for (jVar = 0; jVar < nVar; jVar++) {
                  bufDSend[bufOffset] = jacBlock[iVar][jVar];
                  bufOffset++;
                }
              }
            }

            break;

          case PERIODIC_IMPLICIT:

            /*--- Communicate the solution from our master set of periodic
             nodes (from the linear solver perspective) to the passive
             periodic nodes on the matching face. This is done at the
             end of the iteration to synchronize the solution after the
             linear solve. ---*/

            for (iVar = 0; iVar < nVar; iVar++) {
              bufDSend[bufOffset+iVar] = baseNodes->GetSolution(iPoint, iVar);
            }

            /*--- Rotate the momentum components of the solution array. ---*/

            if (rotatePeriodic) {
              Rotate(zeros, &baseNodes->GetSolution(iPoint)[1], &bufDSend[bufOffset+1]);
            }

            break;

          case PERIODIC_LAPLACIAN:

            /*--- For JST, the undivided Laplacian must be computed
             consistently by using the complete control volume info
             from both sides of the periodic face. ---*/

            for (iVar = 0; iVar < nVar; iVar++)
              undLapl[iVar] = 0.0;

            for (auto jPoint : geometry->nodes->GetPoints(iPoint)) {

              /*--- Avoid periodic boundary points so that we do not
               duplicate edges on both sides of the periodic BC. ---*/

              if (!geometry->nodes->GetPeriodicBoundary(jPoint)) {

                /*--- Solution differences ---*/

                for (iVar = 0; iVar < nVar; iVar++)
                diff[iVar] = (baseNodes->GetSolution(iPoint, iVar) -
                              baseNodes->GetSolution(jPoint,iVar));

                /*--- Correction for compressible flows (use enthalpy) ---*/

                if (!(config->GetKindRegime() == EnumRegime::INCOMPRESSIBLE)) {
                  pressureI   = baseNodes->GetPressure(iPoint);
                  pressureJ   = baseNodes->GetPressure(jPoint);
                  diff[nVar-1] = ((baseNodes->GetSolution(iPoint,nVar-1) + pressureI) -
                                  (baseNodes->GetSolution(jPoint,nVar-1) + pressureJ));
                }

                boundaryI = geometry->nodes->GetPhysicalBoundary(iPoint);
                boundaryJ = geometry->nodes->GetPhysicalBoundary(jPoint);

                /*--- Both points inside the domain, or both in the boundary ---*/
                /*--- iPoint inside the domain, jPoint on the boundary ---*/

                if (!boundaryI || boundaryJ) {
                  if (geometry->nodes->GetDomain(iPoint)){
                    for (iVar = 0; iVar< nVar; iVar++)
                    undLapl[iVar] -= diff[iVar];
                  }
                }
              }
            }

            /*--- Store the components to be communicated in the buffer. ---*/

            for (iVar = 0; iVar < nVar; iVar++)
              bufDSend[bufOffset+iVar] = undLapl[iVar];

            /*--- Rotate the momentum components of the Laplacian. ---*/

            if (rotatePeriodic) {
              Rotate(zeros, &undLapl[1], &bufDSend[bufOffset+1]);
            }

            break;

          case PERIODIC_MAX_EIG:

            /*--- Simple summation of eig calc on both periodic faces. ---*/

            bufDSend[bufOffset] = baseNodes->GetLambda(iPoint);

            break;

          case PERIODIC_SENSOR: {
            const bool msw = config->GetKindUpwindFlow() == UPWIND::MSW;

            /*--- For the centered schemes, the sensor must be computed
             consistently using info from the entire control volume
             on both sides of the periodic face. ---*/

            sensorI = 0; sensorJ = 0;
            for (auto jPoint : geometry->nodes->GetPoints(iPoint)) {

              /*--- Avoid halos and boundary points so that we don't
               duplicate edges on both sides of the periodic BC. ---*/

              if (geometry->nodes->GetPeriodicBoundary(jPoint)) continue;

              /*--- Use density instead of pressure for incomp. flows. ---*/

              if (config->GetKindRegime() == EnumRegime::INCOMPRESSIBLE) {
                pressureI = baseNodes->GetDensity(iPoint);
                pressureJ = baseNodes->GetDensity(jPoint);
              } else {
                pressureI = baseNodes->GetPressure(iPoint);
                pressureJ = baseNodes->GetPressure(jPoint);
              }

              boundaryI = geometry->nodes->GetPhysicalBoundary(iPoint);
              boundaryJ = geometry->nodes->GetPhysicalBoundary(jPoint);

              /*--- Both points inside domain, or both on boundary ---*/
              /*--- iPoint inside the domain, jPoint on the boundary ---*/

              if ((!boundaryI || boundaryJ) && geometry->nodes->GetDomain(iPoint)) {
                if (msw) {
                  sensorI = fmax(sensorI, fabs(pressureJ - pressureI)) / fmin(pressureI, pressureJ);
                } else {
                  sensorI += (pressureJ - pressureI);
                  sensorJ += (pressureI + pressureJ);
                }
              }

            }

            /*--- Store the sensor increments to buffer. After summing
             all contributions, these will be divided. ---*/

            bufDSend[bufOffset] = sensorI;
            bufOffset++;
            bufDSend[bufOffset] = sensorJ;

          } break;

          case PERIODIC_SOL_GG:
          case PERIODIC_SOL_GG_R:
          case PERIODIC_PRIM_GG:
          case PERIODIC_PRIM_GG_R:

            /*--- Access and rotate the partial G-G gradient. These will be
             summed on both sides of the periodic faces before dividing
             by the volume to complete the Green-Gauss gradient calc. ---*/

            for (iVar = 0; iVar < icount; iVar++) {
              for (iDim = 0; iDim < nDim; iDim++) {
                jacBlock[iVar][iDim] = gradient(iPoint, iVar, iDim);
              }
            }

            /*--- Rotate the gradients in x,y,z space for all variables. ---*/

            for (iVar = 0; iVar < icount; iVar++) {
              Rotate(zeros, jacBlock[iVar], rotBlock[iVar]);
            }

            /*--- Rotate the vector components of the solution. ---*/

            if (rotatePeriodic) {
              for (iDim = 0; iDim < nDim; iDim++) {
                su2double dDiDim[3] = {0.0};
                for (iVar = 1; iVar < 1+nDim; ++iVar) {
                  dDiDim[iVar-1] = rotBlock(iVar, iDim);
                }
                su2double rotated[3] = {0.0};
                Rotate(zeros, dDiDim, rotated);
                for (iVar = 1; iVar < 1+nDim; ++iVar) {
                  rotBlock(iVar, iDim) = rotated[iVar-1];
                }
              }
            }

            /*--- Store the partial gradient in the buffer. ---*/

            for (iVar = 0; iVar < icount; iVar++) {
              for (iDim = 0; iDim < nDim; iDim++) {
                bufDSend[bufOffset+iVar*nDim+iDim] = rotBlock[iVar][iDim];
              }
            }

            break;

          case PERIODIC_SOL_LS: case PERIODIC_SOL_ULS:
          case PERIODIC_SOL_LS_R: case PERIODIC_SOL_ULS_R:
          case PERIODIC_PRIM_LS: case PERIODIC_PRIM_ULS:
          case PERIODIC_PRIM_LS_R: case PERIODIC_PRIM_ULS_R:

            /*--- For L-S gradient calculations with rotational periodicity,
             we will need to rotate the x,y,z components. To make the process
             easier, we choose to rotate the initial periodic point and their
             neighbor points into their location on the donor marker before
             computing the terms that we need to communicate. ---*/

            /*--- Set a flag for unweighted or weighted least-squares. ---*/

            switch(commType) {
              case PERIODIC_SOL_ULS:
              case PERIODIC_SOL_ULS_R:
              case PERIODIC_PRIM_ULS:
              case PERIODIC_PRIM_ULS_R:
                weighted = false;
                break;
              default:
                weighted = true;
                break;
            }

            /*--- Get coordinates for the current point. ---*/

            coordI = geometry->nodes->GetCoord(iPoint);

            /*--- Get the position vector from rotation center to point. ---*/

            GeometryToolbox::Distance(nDim, coordI, center, distance);

            /*--- Compute transformed point coordinates. ---*/

            Rotate(translation, distance, rotCoordI);

            /*--- Get conservative solution and rotate if necessary. ---*/

            for (iVar = 0; iVar < icount; iVar++)
              rotPrimI[iVar] = field(iPoint, iVar);

            if (rotatePeriodic) {
              Rotate(zeros, &field(iPoint,1), &rotPrimI[1]);
            }

            /*--- Inizialization of variables ---*/

            cvector.resize(icount,nDim) = su2double(0.0);

            r11 = 0.0;   r12 = 0.0;   r22 = 0.0;
            r13 = 0.0; r23A = 0.0; r23B = 0.0;  r33 = 0.0;

            for (auto jPoint : geometry->nodes->GetPoints(iPoint)) {

              /*--- Avoid periodic boundary points so that we do not
               duplicate edges on both sides of the periodic BC. ---*/

              if (!geometry->nodes->GetPeriodicBoundary(jPoint)) {

                /*--- Get coordinates for the neighbor point. ---*/

                coordJ = geometry->nodes->GetCoord(jPoint);

                /*--- Get the position vector from rotation center. ---*/

                GeometryToolbox::Distance(nDim, coordJ, center, distance);

                /*--- Compute transformed point coordinates. ---*/

                Rotate(translation, distance, rotCoordJ);

                /*--- Get conservative solution and rotate if necessary. ---*/

                for (iVar = 0; iVar < icount; iVar++)
                  rotPrim_j[iVar] = field(jPoint,iVar);

                if (rotatePeriodic) {
                  Rotate(zeros, &field(jPoint,1), &rotPrim_j[1]);
                }

                if (weighted) {
                  weight = GeometryToolbox::SquaredDistance(nDim, rotCoordJ, rotCoordI);
                } else {
                  weight = 1.0;
                }

                /*--- Sumations for entries of upper triangular matrix R ---*/

                if (weight != 0.0) {

                  r11 += ((rotCoordJ[0]-rotCoordI[0])*
                          (rotCoordJ[0]-rotCoordI[0])/weight);
                  r12 += ((rotCoordJ[0]-rotCoordI[0])*
                          (rotCoordJ[1]-rotCoordI[1])/weight);
                  r22 += ((rotCoordJ[1]-rotCoordI[1])*
                          (rotCoordJ[1]-rotCoordI[1])/weight);

                  if (nDim == 3) {
                    r13   += ((rotCoordJ[0]-rotCoordI[0])*
                              (rotCoordJ[2]-rotCoordI[2])/weight);
                    r23A += ((rotCoordJ[1]-rotCoordI[1])*
                              (rotCoordJ[2]-rotCoordI[2])/weight);
                    r23B += ((rotCoordJ[0]-rotCoordI[0])*
                              (rotCoordJ[2]-rotCoordI[2])/weight);
                    r33   += ((rotCoordJ[2]-rotCoordI[2])*
                              (rotCoordJ[2]-rotCoordI[2])/weight);
                  }

                  /*--- Entries of c:= transpose(A)*b ---*/

                  for (iVar = 0; iVar < icount; iVar++)
                  for (iDim = 0; iDim < nDim; iDim++)
                  cvector(iVar,iDim) += ((rotCoordJ[iDim]-rotCoordI[iDim])*
                                          (rotPrim_j[iVar]-rotPrimI[iVar])/weight);

                }
              }
            }

            /*--- We store and communicate the increments for the matching
             upper triangular matrix (weights) and the r.h.s. vector.
             These will be accumulated before completing the L-S gradient
             calculation for each periodic point. ---*/

            if (nDim == 2) {
              bufDSend[bufOffset] = r11;   bufOffset++;
              bufDSend[bufOffset] = r12;   bufOffset++;
              bufDSend[bufOffset] = 0.0;   bufOffset++;
              bufDSend[bufOffset] = r22;   bufOffset++;
            }
            if (nDim == 3) {
              bufDSend[bufOffset] = r11;   bufOffset++;
              bufDSend[bufOffset] = r12;   bufOffset++;
              bufDSend[bufOffset] = r13;   bufOffset++;

              bufDSend[bufOffset] = 0.0;   bufOffset++;
              bufDSend[bufOffset] = r22;   bufOffset++;
              bufDSend[bufOffset] = r23A; bufOffset++;

              bufDSend[bufOffset] = 0.0;   bufOffset++;
              bufDSend[bufOffset] = r23B; bufOffset++;
              bufDSend[bufOffset] = r33;   bufOffset++;
            }

            for (iVar = 0; iVar < icount; iVar++) {
              for (iDim = 0; iDim < nDim; iDim++) {
                bufDSend[bufOffset] = cvector(iVar,iDim);
                bufOffset++;
              }
            }

            break;

          case PERIODIC_LIM_PRIM_1:
          case PERIODIC_LIM_SOL_1:

            /*--- The first phase of the periodic limiter calculation
             ensures that the proper min and max of the solution are found
             among all nodes adjacent to periodic faces. ---*/

            /*--- We send the min and max over "our" neighbours. ---*/

            for (iVar = 0; iVar < icount; iVar++) {
              Sol_Min[iVar] = baseNodes->GetSolutionMin()(iPoint, iVar);
              Sol_Max[iVar] = baseNodes->GetSolutionMax()(iPoint, iVar);
            }

            /*--- The velocity of each neighbour is rotated before taking the min and max of its
             components (the rotated min and max vectors do not bound the rotated components).
             The min/max stored so far (the value of the point, or what was accumulated from
             other periodic pairs) are a range for each component, which is rotated as a box. ---*/

            if (rotation) rotateBox(&Sol_Min[1], &Sol_Max[1]);

            for (auto jPoint : geometry->nodes->GetPoints(iPoint)) {
              updateMinMax(field[jPoint], rotation);
            }

            for (iVar = 0; iVar < icount; iVar++) {
              bufDSend[bufOffset+iVar]        = Sol_Min[iVar];
              bufDSend[bufOffset+icount+iVar] = Sol_Max[iVar];
            }

            /*--- Preserve the original arithmetic for translational periodicity, including its AD recording. ---*/
            if (rotatePeriodic && !rotation) {
              Rotate(zeros, &Sol_Min[1], &bufDSend[bufOffset+1]);
              Rotate(zeros, &Sol_Max[1], &bufDSend[bufOffset+icount+1]);
            }

            /*--- The limiters of the velocity components cannot be compared across a rotation
             (second phase). Instead, we also send the min and max, over "our" edges, of the
             reconstruction increments (computed as in computeLimiters_impl) with the velocity
             part rotated, the periodic match then computes its limiters with the complete
             stencil. Without rotation these are zero, i.e. they have no effect. ---*/

            if ((commType == PERIODIC_LIM_PRIM_1) && (countPerPoint == 4*icount)) {

              for (auto iField = 0u; iField < icount; iField++)
                Sol_Min[iField] = Sol_Max[iField] = 0.0;

              if (rotation) {
                for (auto jPoint : geometry->nodes->GetPoints(iPoint)) {
                  reconstructionIncrements(iPoint, jPoint, rotPrimI);
                  updateMinMax(rotPrimI, true);
                }
              }

              for (auto iField = 0u; iField < icount; iField++) {
                bufDSend[bufOffset+2*icount+iField] = Sol_Min[iField];
                bufDSend[bufOffset+3*icount+iField] = Sol_Max[iField];
              }
            }

            break;

          case PERIODIC_LIM_PRIM_2:
          case PERIODIC_LIM_SOL_2:

            /*--- The second phase of the periodic limiter calculation
             ensures that the correct minimum value of the limiter is
             found for a node on a periodic face and stores it. ---*/

            for (iVar = 0; iVar < icount; iVar++) {
              bufDSend[bufOffset+iVar] = limiter(iPoint, iVar);
            }

            /*--- The limiters of the velocity components cannot be compared across a rotation,
             they were computed with the complete stencil (see the first phase), we send
             a value that is never the minimum. ---*/

            if (rotation) {
              for (auto iCoordinate = 0u; iCoordinate < nDim; iCoordinate++)
                bufDSend[bufOffset+1+iCoordinate] = std::numeric_limits<passivedouble>::max();
            } else if (rotatePeriodic) {
              Rotate(zeros, &limiter(iPoint,1), &bufDSend[bufOffset+1]);
            }

            break;

          default:
            SU2_MPI::Error("Unrecognized quantity for periodic communication.",
                           CURRENT_FUNCTION);
            break;
        }
      }
      END_SU2_OMP_FOR

      /*--- Launch the point-to-point MPI send for this message. ---*/

      geometry->PostPeriodicSends(geometry, config, mpiType, countPerPoint, iMessage);

    }
  }

  delete [] diff;
  delete [] undLapl;
  delete [] Sol_Min;
  delete [] Sol_Max;
  delete [] rotPrimI;
  delete [] rotPrim_j;

}

void CSolver::CompletePeriodicComms(CGeometry *geometry,
                                    const CConfig *config,
                                    unsigned short periodicIndex,
                                    unsigned short commType) {
  SU2_ZONE_SCOPED

  /*--- Check for dummy communication. ---*/

  if (commType == PERIODIC_NONE) return;

  /*--- Set the size of the data packet and type depending on quantity. ---*/

  unsigned short countPerPoint = 0, icount = 0, jcount = 0;
  CommType mpiType{};
  GetPeriodicCommCountAndType(config, commType, countPerPoint, mpiType, icount, jcount);

  /*--- Local variables ---*/

  unsigned short nPeriodic = config->GetnMarkerPeriodic();
  unsigned short iDim, jDim, iVar, jVar, iPeriodic, nNeighbor;

  unsigned long iPoint, iRecv, nRecv, msgOffset, bufOffset;

  int source, iMessage, jRecv;

  /*--- Status is global so all threads can see the result of Waitany. ---*/
  static SU2_MPI::Status status;

  auto *diff = new su2double[nVar];

  su2double timeStep, volume;

  su2double **valJacobianI = nullptr;
  if ((commType == PERIODIC_RESIDUAL) && implicitPeriodic) {
    valJacobianI = new su2double* [nVar];
    for (iVar = 0; iVar < nVar; iVar++)
      valJacobianI[iVar] = new su2double [nVar];
  }

  /*--- Set some local pointers to make access simpler. ---*/

  const su2double *bufDRecv = geometry->bufDPeriodicRecv;

  const unsigned short *bufSRecv = geometry->bufSPeriodicRecv;

  /*--- Handle the different types of gradient and limiter. ---*/

  auto& gradient = PeriodicCommHelpers::SelectGradient(baseNodes, commType);
  auto& limiter = PeriodicCommHelpers::SelectLimiter(baseNodes, commType);

  /*--- Store the data that was communicated into the appropriate
   location within the local class data structures. ---*/

  if (geometry->nPeriodicRecv > 0) {

    for (iMessage = 0; iMessage < geometry->nPeriodicRecv; iMessage++) {

      /*--- For efficiency, recv the messages dynamically based on
       the order they arrive. ---*/

#ifdef HAVE_MPI
      /*--- Once we have recv'd a message, get the source rank. ---*/
      int ind;
      SU2_OMP_SAFE_GLOBAL_ACCESS(SU2_MPI::Waitany(geometry->nPeriodicRecv, geometry->reqPeriodicRecv, &ind, &status);)
      source = status.MPI_SOURCE;
#else
      /*--- For serial calculations, we know the rank. ---*/
      source = rank;
      SU2_OMP_BARRIER
#endif

      /*--- We know the offsets based on the source rank. ---*/

      jRecv = geometry->periodicRecv2Neighbor[source];

      /*--- Get the offset in the buffer for the start of this message. ---*/

      msgOffset = geometry->nPointPeriodicRecv[jRecv];

      /*--- Get the number of packets to be received in this message. ---*/

      nRecv = (geometry->nPointPeriodicRecv[jRecv+1] -
               geometry->nPointPeriodicRecv[jRecv]);

      SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
      for (iRecv = 0; iRecv < nRecv; iRecv++) {

        /*--- Get the local index for this communicated data. ---*/

        iPoint    = geometry->localPointPeriodicRecv[msgOffset  + iRecv];
        iPeriodic = geometry->localMarkerPeriodicRecv[msgOffset + iRecv];

        /*--- While all periodic face data was accumulated, we only store
         the values for the current pair of periodic faces. This is slightly
         inefficient when we have multiple pairs of periodic faces, but
         it simplifies the communications. ---*/

        if ((iPeriodic == periodicIndex) ||
            (iPeriodic == periodicIndex + nPeriodic/2)) {

          /*--- Compute the offset in the recv buffer for this point. ---*/

          bufOffset = (msgOffset + iRecv)*countPerPoint;

          /*--- Store the data correctly depending on the quantity. ---*/

          switch (commType) {

            case PERIODIC_VOLUME:

              /*--- The periodic points need to keep track of their
               total volume spread across the periodic faces. ---*/

              volume = (bufDRecv[bufOffset] +
                        geometry->nodes->GetPeriodicVolume(iPoint));
              geometry->nodes->SetPeriodicVolume(iPoint, volume);

              break;

            case PERIODIC_NEIGHBORS:

              /*--- Store the extra neighbors on the periodic face. ---*/

              nNeighbor = (geometry->nodes->GetnNeighbor(iPoint) +
                           bufSRecv[bufOffset]);
              geometry->nodes->SetnNeighbor(iPoint, nNeighbor);

              break;

            case PERIODIC_RESIDUAL:

              /*--- Add contributions to total residual. ---*/

              linSysRes.AddBlock(iPoint, &bufDRecv[bufOffset]);
              bufOffset += nVar;

              /*--- Check the computed time step against the donor
               value and keep the minimum in order to be conservative. ---*/

              timeStep = baseNodes->GetDeltaTime(iPoint);
              if (bufDRecv[bufOffset] < timeStep)
                baseNodes->SetDeltaTime(iPoint,bufDRecv[bufOffset]);
              bufOffset++;

              /*--- For implicit integration, we choose the first
               periodic face of each pair to be the master/owner of
               the solution for the linear system while fixing the
               solution at the matching face during the solve. Here,
               we remove the Jacobian and residual contributions from
               the passive face such that it does not participate in
               the linear solve. ---*/

              if (implicitPeriodic) {

                for (iVar = 0; iVar < nVar; iVar++) {
                  for (jVar = 0; jVar < nVar; jVar++) {
                    valJacobianI[iVar][jVar] = bufDRecv[bufOffset];
                    bufOffset++;
                  }
                }

                jacobian.AddBlock2Diag(iPoint, valJacobianI);

                if (iPeriodic == periodicIndex + nPeriodic/2) {
                  for (iVar = 0; iVar < nVar; iVar++) {
                    linSysRes(iPoint, iVar) = 0.0;
                    jacobian.DeleteValsRowi(iPoint, iVar);
                  }
                }

              }

              break;

            case PERIODIC_IMPLICIT:

              /*--- For implicit integration, we choose the first
               periodic face of each pair to be the master/owner of
               the solution for the linear system while fixing the
               solution at the matching face during the solve. Here,
               we are updating the solution at the passive nodes
               using the new solution from the master. ---*/

              if ((implicitPeriodic) &&
                  (iPeriodic == periodicIndex + nPeriodic/2)) {

                /*--- Directly set the solution on the passive periodic
                 face that is provided from the master. ---*/

                for (iVar = 0; iVar < nVar; iVar++) {
                  baseNodes->SetSolution(iPoint, iVar, bufDRecv[bufOffset]);
                  baseNodes->SetSolutionOld(iPoint, iVar, bufDRecv[bufOffset]);
                  bufOffset++;
                }

              }

              break;

            case PERIODIC_LAPLACIAN:

              /*--- Adjust the undivided Laplacian. The accumulation was
               with a subtraction before communicating, so now just add. ---*/

              for (iVar = 0; iVar < nVar; iVar++)
                baseNodes->AddUndLapl(iPoint, iVar, bufDRecv[bufOffset+iVar]);

              break;

            case PERIODIC_MAX_EIG:

              /*--- Simple accumulation of the max eig on periodic faces. ---*/

              baseNodes->AddLambda(iPoint,bufDRecv[bufOffset]);

              break;

            case PERIODIC_SENSOR:

              /*--- Simple accumulation of the sensors on periodic faces. ---*/

              if (config->GetKindUpwindFlow() == UPWIND::MSW) {
                iPointUndLapl[iPoint] = fmax(iPointUndLapl[iPoint], bufDRecv[bufOffset++]);
                jPointUndLapl[iPoint] = 1;
              } else {
                iPointUndLapl[iPoint] += bufDRecv[bufOffset++];
                jPointUndLapl[iPoint] += bufDRecv[bufOffset];
              }

              break;

            case PERIODIC_SOL_GG:
            case PERIODIC_SOL_GG_R:
            case PERIODIC_PRIM_GG:
            case PERIODIC_PRIM_GG_R:

              /*--- For G-G, we accumulate partial gradients then compute
               the final value using the entire volume of the periodic cell. ---*/

              for (iVar = 0; iVar < icount; iVar++)
                for (iDim = 0; iDim < nDim; iDim++)
                  gradient(iPoint, iVar, iDim) += bufDRecv[bufOffset+iVar*nDim+iDim];

              break;

            case PERIODIC_SOL_LS: case PERIODIC_SOL_ULS:
            case PERIODIC_SOL_LS_R: case PERIODIC_SOL_ULS_R:
            case PERIODIC_PRIM_LS: case PERIODIC_PRIM_ULS:
            case PERIODIC_PRIM_LS_R: case PERIODIC_PRIM_ULS_R:

              /*--- For L-S, we build the upper triangular matrix and the
               r.h.s. vector by accumulating from all periodic partial
               control volumes. ---*/

              for (iDim = 0; iDim < nDim; iDim++) {
                for (jDim = 0; jDim < nDim; jDim++) {
                  baseNodes->AddRmatrix(iPoint, iDim,jDim,bufDRecv[bufOffset]);
                  bufOffset++;
                }
              }
              for (iVar = 0; iVar < icount; iVar++) {
                for (iDim = 0; iDim < nDim; iDim++) {
                  gradient(iPoint, iVar, iDim) += bufDRecv[bufOffset];
                  bufOffset++;
                }
              }

              break;

            case PERIODIC_LIM_PRIM_1:
            case PERIODIC_LIM_SOL_1:

              /*--- Update solution min/max with min/max between "us" and
               the periodic match plus its neighbors, computation will need to
               be concluded on "our" side to account for "our" neighbors. ---*/

              for (iVar = 0; iVar < icount; iVar++) {

                /*--- Solution minimum. ---*/

                su2double solutionMin = min(baseNodes->GetSolutionMin()(iPoint, iVar),
                                             bufDRecv[bufOffset+iVar]);
                baseNodes->GetSolutionMin()(iPoint, iVar) = solutionMin;

                /*--- Solution maximum. ---*/

                su2double solutionMax = max(baseNodes->GetSolutionMax()(iPoint, iVar),
                                             bufDRecv[bufOffset+icount+iVar]);
                baseNodes->GetSolutionMax()(iPoint, iVar) = solutionMax;
              }

              /*--- Min/max reconstruction increments over the edges of the periodic match,
               used to start the search over "our" edges (only with rotation). ---*/

              if ((commType == PERIODIC_LIM_PRIM_1) && (countPerPoint == 4*icount) && !periodicProj.empty()) {
                auto* projections = GetPeriodicProjection(iPoint);
                assert(projections != nullptr);
                for (auto iField = 0u; iField < icount; iField++) {
                  projections[iField] = min(projections[iField], bufDRecv[bufOffset+2*icount+iField]);
                  projections[icount+iField] = max(projections[icount+iField],
                                                   bufDRecv[bufOffset+3*icount+iField]);
                }
              }

              break;

            case PERIODIC_LIM_PRIM_2:
            case PERIODIC_LIM_SOL_2:

              /*--- Check the min values found on the matching periodic
               faces for the limiter, and store the proper min value. ---*/

              for (iVar = 0; iVar < icount; iVar++)
                limiter(iPoint, iVar) = min(limiter(iPoint, iVar), bufDRecv[bufOffset+iVar]);

              break;

            default:

              SU2_MPI::Error("Unrecognized quantity for periodic communication.",
                             CURRENT_FUNCTION);
              break;

          }
        }
      }
      END_SU2_OMP_FOR
    }

    /*--- Verify that all non-blocking point-to-point sends have finished.
     Note that this should be satisfied, as we have received all of the
     data in the loop above at this point. ---*/

#ifdef HAVE_MPI
    SU2_OMP_SAFE_GLOBAL_ACCESS(SU2_MPI::Waitall(geometry->nPeriodicSend, geometry->reqPeriodicSend, MPI_STATUS_IGNORE);)
#endif
  }

  delete [] diff;

  if (valJacobianI)
    for (iVar = 0; iVar < nVar; iVar++)
      delete [] valJacobianI[iVar];
  delete [] valJacobianI;

}

void CSolver::GetCommCountAndType(const CConfig* config,
                                  MpiQuantities commType,
                                  unsigned short &countPerPoint,
                                  CommType &mpiType) const {
  SU2_ZONE_SCOPED
  switch (commType) {
    case MpiQuantities::SOLUTION:
    case MpiQuantities::SOLUTION_OLD:
    case MpiQuantities::UNDIVIDED_LAPLACIAN:
    case MpiQuantities::SOLUTION_LIMITER:
      countPerPoint  = nVar;
      mpiType         = CommType::DOUBLE;
      break;
    case MpiQuantities::MAX_EIGENVALUE:
    case MpiQuantities::SENSOR:
      countPerPoint  = 1;
      mpiType         = CommType::DOUBLE;
      break;
    case MpiQuantities::SOLUTION_GRADIENT:
    case MpiQuantities::SOLUTION_GRAD_REC:
      countPerPoint  = nVar*nDim;
      mpiType         = CommType::DOUBLE;
      break;
    case MpiQuantities::PRIMITIVE_GRADIENT:
    case MpiQuantities::PRIMITIVE_GRAD_REC:
      countPerPoint  = nPrimVarGrad*nDim;
      mpiType         = CommType::DOUBLE;
      break;
    case MpiQuantities::PRIMITIVE_LIMITER:
      countPerPoint  = nPrimVarGrad;
      mpiType         = CommType::DOUBLE;
      break;
    case MpiQuantities::SOLUTION_EDDY:
      countPerPoint  = nVar+1;
      mpiType         = CommType::DOUBLE;
      break;
    case MpiQuantities::STOCH_SOURCE_LANG:
      countPerPoint  = nDim;
      mpiType         = CommType::DOUBLE;
      break;
    case MpiQuantities::DES_LENGTHSCALE:
      countPerPoint  = 1;
      mpiType         = CommType::DOUBLE;
      break;
    case MpiQuantities::SOLUTION_FEA:
      if (config->GetTimeDomain())
        countPerPoint  = nVar*3;
      else
        countPerPoint  = nVar;
      mpiType         = CommType::DOUBLE;
      break;
    case MpiQuantities::AUXVAR_GRADIENT:
      countPerPoint  = nDim*baseNodes->GetnAuxVar();
      mpiType         = CommType::DOUBLE;
      break;
    case MpiQuantities::MESH_DISPLACEMENTS:
      countPerPoint  = nDim;
      mpiType         = CommType::DOUBLE;
      break;
    case MpiQuantities::SOLUTION_TIME_N:
      countPerPoint  = nVar;
      mpiType         = CommType::DOUBLE;
      break;
    case MpiQuantities::SOLUTION_TIME_N1:
      countPerPoint  = nVar;
      mpiType         = CommType::DOUBLE;
      break;
    case MpiQuantities::MOM_COEFF:
      countPerPoint  = 1;
      mpiType         = CommType::DOUBLE;
      break;
    case MpiQuantities::MOM_CORRECTION:
      countPerPoint  = nDim;
      mpiType         = CommType::DOUBLE;
      break;
    case MpiQuantities::HBYA_CORRECTION:
      countPerPoint  = nDim;
      mpiType         = CommType::DOUBLE;
      break;
    default:
      SU2_MPI::Error("Unrecognized quantity for point-to-point MPI comms.",
                     CURRENT_FUNCTION);
      break;
  }
}

namespace CommHelpers {
  CVectorOfMatrix& SelectGradient(CVariable* nodes, MpiQuantities commType) {
    switch(commType) {
      case MpiQuantities::SOLUTION_GRAD_REC: return nodes->GetGradientReconstruction();
      case MpiQuantities::PRIMITIVE_GRADIENT: return nodes->GetGradientPrimitive();
      case MpiQuantities::PRIMITIVE_GRAD_REC: return nodes->GetGradientReconstruction();
      case MpiQuantities::AUXVAR_GRADIENT: return nodes->GetAuxVarGradient();
      default: return nodes->GetGradient();
    }
  }

  su2activematrix& SelectLimiter(CVariable* nodes, MpiQuantities commType) {
    if (commType == MpiQuantities::PRIMITIVE_LIMITER) return nodes->GetLimiterPrimitive();
    return nodes->GetLimiter();
  }
}

void CSolver::InitiateComms(CGeometry *geometry,
                            const CConfig *config,
                            MpiQuantities commType) {
  SU2_ZONE_SCOPED

  /*--- Local variables ---*/

  unsigned short iVar, iDim;
  unsigned short countPerPoint = 0;
  CommType mpiType{};

  unsigned long iPoint, msgOffset, bufOffset;

  int iMessage, iSend, nSend;

  /*--- Set the size of the data packet and type depending on quantity. ---*/

  GetCommCountAndType(config, commType, countPerPoint, mpiType);

  /*--- Check to make sure we have created a large enough buffer
   for these comms during preprocessing. This is only for the su2double
   buffer. It will be reallocated whenever we find a larger count
   per point. After the first cycle of comms, this should be inactive. ---*/

  geometry->AllocateP2PComms(countPerPoint);

  /*--- Set some local pointers to make access simpler. ---*/

  su2double *bufDSend = geometry->bufDP2PSend;

  /*--- Handle the different types of gradient and limiter. ---*/

  const auto nVarGrad = countPerPoint / nDim;
  auto& gradient = CommHelpers::SelectGradient(baseNodes, commType);
  auto& limiter = CommHelpers::SelectLimiter(baseNodes, commType);

  /*--- Load the specified quantity from the solver into the generic
   communication buffer in the geometry class. ---*/

  if (geometry->nP2PSend > 0) {

    /*--- Post all non-blocking recvs first before sends. ---*/

    geometry->PostP2PRecvs(geometry, config, mpiType, countPerPoint, false);

    for (iMessage = 0; iMessage < geometry->nP2PSend; iMessage++) {

      /*--- Get the offset in the buffer for the start of this message. ---*/

      msgOffset = geometry->nPointP2PSend[iMessage];

      /*--- Total count can include multiple pieces of data per element. ---*/

      nSend = (geometry->nPointP2PSend[iMessage+1] -
               geometry->nPointP2PSend[iMessage]);

      SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
      for (iSend = 0; iSend < nSend; iSend++) {

        /*--- Get the local index for this communicated data. ---*/

        iPoint = geometry->localPointP2PSend[msgOffset + iSend];

        /*--- Compute the offset in the recv buffer for this point. ---*/

        bufOffset = (msgOffset + iSend)*countPerPoint;

        switch (commType) {
          case MpiQuantities::SOLUTION:
            for (iVar = 0; iVar < nVar; iVar++)
              bufDSend[bufOffset+iVar] = baseNodes->GetSolution(iPoint, iVar);
            break;
          case MpiQuantities::SOLUTION_OLD:
            for (iVar = 0; iVar < nVar; iVar++)
              bufDSend[bufOffset+iVar] = baseNodes->GetSolutionOld(iPoint, iVar);
            break;
          case MpiQuantities::SOLUTION_EDDY:
            for (iVar = 0; iVar < nVar; iVar++)
              bufDSend[bufOffset+iVar] = baseNodes->GetSolution(iPoint, iVar);
            bufDSend[bufOffset+nVar]   = baseNodes->GetmuT(iPoint);
            break;
          case MpiQuantities::STOCH_SOURCE_LANG:
            for (iDim = 0; iDim < nDim; iDim++)
              bufDSend[bufOffset+iDim] = baseNodes->GetLangevinSourceTerms(iPoint, iDim);
            break;
          case MpiQuantities::DES_LENGTHSCALE:
            bufDSend[bufOffset] = baseNodes->GetDESLengthScale(iPoint);
            break;
          case MpiQuantities::UNDIVIDED_LAPLACIAN:
            for (iVar = 0; iVar < nVar; iVar++)
              bufDSend[bufOffset+iVar] = baseNodes->GetUndividedLaplacian(iPoint, iVar);
            break;
          case MpiQuantities::SOLUTION_LIMITER:
          case MpiQuantities::PRIMITIVE_LIMITER:
            for (iVar = 0; iVar < countPerPoint; iVar++)
              bufDSend[bufOffset+iVar] = limiter(iPoint, iVar);
            break;
          case MpiQuantities::MAX_EIGENVALUE:
            bufDSend[bufOffset] = baseNodes->GetLambda(iPoint);
            break;
          case MpiQuantities::SENSOR:
            bufDSend[bufOffset] = baseNodes->GetSensor(iPoint);
            break;
          case MpiQuantities::SOLUTION_GRADIENT:
          case MpiQuantities::PRIMITIVE_GRADIENT:
          case MpiQuantities::SOLUTION_GRAD_REC:
          case MpiQuantities::PRIMITIVE_GRAD_REC:
          case MpiQuantities::AUXVAR_GRADIENT:
            for (iVar = 0; iVar < nVarGrad; iVar++)
              for (iDim = 0; iDim < nDim; iDim++)
                bufDSend[bufOffset+iVar*nDim+iDim] = gradient(iPoint, iVar, iDim);
            break;
          case MpiQuantities::SOLUTION_FEA:
            for (iVar = 0; iVar < nVar; iVar++) {
              bufDSend[bufOffset+iVar] = baseNodes->GetSolution(iPoint, iVar);
              if (config->GetTimeDomain()) {
                bufDSend[bufOffset+nVar+iVar]   = baseNodes->GetSolutionVel(iPoint, iVar);
                bufDSend[bufOffset+nVar*2+iVar] = baseNodes->GetSolutionAccel(iPoint, iVar);
              }
            }
            break;
          case MpiQuantities::MESH_DISPLACEMENTS:
            for (iDim = 0; iDim < nDim; iDim++)
              bufDSend[bufOffset+iDim] = baseNodes->GetBoundDisp(iPoint, iDim);
            break;
          case MpiQuantities::SOLUTION_TIME_N:
            for (iVar = 0; iVar < nVar; iVar++)
              bufDSend[bufOffset+iVar] = baseNodes->GetSolutionTimeN(iPoint, iVar);
            break;
          case MpiQuantities::SOLUTION_TIME_N1:
            for (iVar = 0; iVar < nVar; iVar++)
              bufDSend[bufOffset+iVar] = baseNodes->GetSolutionTimeN1(iPoint, iVar);
            break;
          case MpiQuantities::MOM_COEFF:
            bufDSend[bufOffset] = baseNodes->GetMomCoeff(iPoint);
            break;
          case MpiQuantities::MOM_CORRECTION:
            for (iDim = 0; iDim < nDim; iDim++)
              bufDSend[bufOffset+iDim] = baseNodes->GetMomentumCorrection(iPoint, iDim);
            break; 
          case MpiQuantities::HBYA_CORRECTION:
            for (iDim = 0; iDim < nDim; iDim++)
              bufDSend[bufOffset+iDim] = baseNodes->GetHbyACorrection(iPoint, iDim);
            break; 
          default:
            SU2_MPI::Error("Unrecognized quantity for point-to-point MPI comms.",
                           CURRENT_FUNCTION);
            break;
        }
      }
      END_SU2_OMP_FOR

      /*--- Launch the point-to-point MPI send for this message. ---*/

      geometry->PostP2PSends(geometry, config, mpiType, countPerPoint, iMessage, false);

    }
  }

}

void CSolver::CompleteComms(CGeometry *geometry,
                            const CConfig *config,
                            MpiQuantities commType) {
  SU2_ZONE_SCOPED

  /*--- Local variables ---*/

  unsigned short iDim, iVar;
  unsigned long iPoint, iRecv, nRecv, msgOffset, bufOffset;
  unsigned short countPerPoint = 0;
  CommType mpiType{};

  int ind, source, iMessage, jRecv;

  /*--- Global status so all threads can see the result of Waitany. ---*/
  static SU2_MPI::Status status;

  /*--- Set the size of the data packet and type depending on quantity. ---*/

  GetCommCountAndType(config, commType, countPerPoint, mpiType);

  /*--- Set some local pointers to make access simpler. ---*/

  const su2double *bufDRecv = geometry->bufDP2PRecv;

  /*--- Handle the different types of gradient and limiter. ---*/

  const auto nVarGrad = countPerPoint / nDim;
  auto& gradient = CommHelpers::SelectGradient(baseNodes, commType);
  auto& limiter = CommHelpers::SelectLimiter(baseNodes, commType);

  /*--- Store the data that was communicated into the appropriate
   location within the local class data structures. ---*/

  if (geometry->nP2PRecv > 0) {

    for (iMessage = 0; iMessage < geometry->nP2PRecv; iMessage++) {

      /*--- For efficiency, recv the messages dynamically based on
       the order they arrive. ---*/

      SU2_OMP_SAFE_GLOBAL_ACCESS(SU2_MPI::Waitany(geometry->nP2PRecv, geometry->reqP2PRecv, &ind, &status);)

      /*--- Once we have recv'd a message, get the source rank. ---*/

      source = status.MPI_SOURCE;

      /*--- We know the offsets based on the source rank. ---*/

      jRecv = geometry->p2PRecv2Neighbor[source];

      /*--- Get the offset in the buffer for the start of this message. ---*/

      msgOffset = geometry->nPointP2PRecv[jRecv];

      /*--- Get the number of packets to be received in this message. ---*/

      nRecv = (geometry->nPointP2PRecv[jRecv+1] -
               geometry->nPointP2PRecv[jRecv]);

      SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
      for (iRecv = 0; iRecv < nRecv; iRecv++) {

        /*--- Get the local index for this communicated data. ---*/

        iPoint = geometry->localPointP2PRecv[msgOffset + iRecv];

        /*--- Compute the offset in the recv buffer for this point. ---*/

        bufOffset = (msgOffset + iRecv)*countPerPoint;

        /*--- Store the data correctly depending on the quantity. ---*/

        switch (commType) {
          case MpiQuantities::SOLUTION:
            for (iVar = 0; iVar < nVar; iVar++)
              baseNodes->SetSolution(iPoint, iVar, bufDRecv[bufOffset+iVar]);
            break;
          case MpiQuantities::SOLUTION_OLD:
            for (iVar = 0; iVar < nVar; iVar++)
              baseNodes->SetSolutionOld(iPoint, iVar, bufDRecv[bufOffset+iVar]);
            break;
          case MpiQuantities::SOLUTION_EDDY:
            for (iVar = 0; iVar < nVar; iVar++)
              baseNodes->SetSolution(iPoint, iVar, bufDRecv[bufOffset+iVar]);
            baseNodes->SetmuT(iPoint,bufDRecv[bufOffset+nVar]);
            break;
          case MpiQuantities::STOCH_SOURCE_LANG:
            for (iDim = 0; iDim < nDim; iDim++)
              baseNodes->SetLangevinSourceTerms(iPoint, iDim, bufDRecv[bufOffset+iDim]);
            break;
          case MpiQuantities::DES_LENGTHSCALE:
            baseNodes->SetDESLengthScale(iPoint, bufDRecv[bufOffset]);
            break;
          case MpiQuantities::UNDIVIDED_LAPLACIAN:
            for (iVar = 0; iVar < nVar; iVar++)
              baseNodes->SetUndLapl(iPoint, iVar, bufDRecv[bufOffset+iVar]);
            break;
          case MpiQuantities::SOLUTION_LIMITER:
          case MpiQuantities::PRIMITIVE_LIMITER:
            for (iVar = 0; iVar < countPerPoint; iVar++)
              limiter(iPoint,iVar) = bufDRecv[bufOffset+iVar];
            break;
          case MpiQuantities::MAX_EIGENVALUE:
            baseNodes->SetLambda(iPoint,bufDRecv[bufOffset]);
            break;
          case MpiQuantities::SENSOR:
            baseNodes->SetSensor(iPoint,bufDRecv[bufOffset]);
            break;
          case MpiQuantities::SOLUTION_GRADIENT:
          case MpiQuantities::PRIMITIVE_GRADIENT:
          case MpiQuantities::SOLUTION_GRAD_REC:
          case MpiQuantities::PRIMITIVE_GRAD_REC:
          case MpiQuantities::AUXVAR_GRADIENT:
            for (iVar = 0; iVar < nVarGrad; iVar++)
              for (iDim = 0; iDim < nDim; iDim++)
                gradient(iPoint,iVar,iDim) = bufDRecv[bufOffset+iVar*nDim+iDim];
            break;
          case MpiQuantities::SOLUTION_FEA:
            for (iVar = 0; iVar < nVar; iVar++) {
              baseNodes->SetSolution(iPoint, iVar, bufDRecv[bufOffset+iVar]);
              if (config->GetTimeDomain()) {
                baseNodes->SetSolutionVel(iPoint, iVar, bufDRecv[bufOffset+nVar+iVar]);
                baseNodes->SetSolutionAccel(iPoint, iVar, bufDRecv[bufOffset+nVar*2+iVar]);
              }
            }
            break;
          case MpiQuantities::MESH_DISPLACEMENTS:
            for (iDim = 0; iDim < nDim; iDim++)
              baseNodes->SetBoundDisp(iPoint, iDim, bufDRecv[bufOffset+iDim]);
            break;
          case MpiQuantities::SOLUTION_TIME_N:
            for (iVar = 0; iVar < nVar; iVar++)
              baseNodes->SetSolutionTimeN(iPoint, iVar, bufDRecv[bufOffset+iVar]);
            break;
          case MpiQuantities::SOLUTION_TIME_N1:
            for (iVar = 0; iVar < nVar; iVar++)
              baseNodes->SetSolutionTimeN1(iPoint, iVar, bufDRecv[bufOffset+iVar]);
            break;
          case MpiQuantities::MOM_COEFF:
            baseNodes->SetMomCoeff(iPoint, bufDRecv[bufOffset]);
            break;
          case MpiQuantities::MOM_CORRECTION:
            for (iDim = 0; iDim < nDim; iDim++)
              baseNodes->SetMomentumCorrection(iPoint, iDim, bufDRecv[bufOffset+iDim]);
            break;
          case MpiQuantities::HBYA_CORRECTION:
            for (iDim = 0; iDim < nDim; iDim++)
              baseNodes->SetHbyACorrection(iPoint, iDim, bufDRecv[bufOffset+iDim]);
            break;
          default:
            SU2_MPI::Error("Unrecognized quantity for point-to-point MPI comms.",
                           CURRENT_FUNCTION);
            break;
        }
      }
      END_SU2_OMP_FOR
    }

    /*--- Verify that all non-blocking point-to-point sends have finished.
     Note that this should be satisfied, as we have received all of the
     data in the loop above at this point. ---*/

#ifdef HAVE_MPI
    SU2_OMP_SAFE_GLOBAL_ACCESS(SU2_MPI::Waitall(geometry->nP2PSend, geometry->reqP2PSend, MPI_STATUS_IGNORE);)
#endif
  }

}

void CSolver::ResetCFLAdapt() {
  SU2_ZONE_SCOPED
  nonLinResSeries.clear();
  oldFunc = 0;
  newFunc = 0;
  nonLinResCounter = 0;
}


void CSolver::AdaptCFLNumber(CGeometry **geometry,
                             CSolver   ***solverContainer,
                             CConfig   *config) {
  SU2_ZONE_SCOPED

  if (config->GetCFLAdapt() != YES) return;

  /* Adapt the CFL number on all multigrid levels using an
   exponential progression with under-relaxation approach. */

  vector<su2double> mgFactor(config->GetnMGLevels()+1,1.0);
  const su2double cflFactorDecrease = config->GetCFLAdaptParam(0);
  const su2double cflFactorIncrease = config->GetCFLAdaptParam(1);
  const su2double cflMin            = config->GetCFLAdaptParam(2);
  const su2double cflMax            = config->GetCFLAdaptParam(3);
  const su2double acceptableLinTol  = config->GetCFLAdaptParam(4);
  const su2double startingIter      = config->GetCFLAdaptParam(5);
  const bool fullComms              = (config->GetCommLevel() == COMM_FULL);

  /* Number of iterations considered to check for stagnation. */
  const auto resCount = min(100ul, config->GetnInnerIter()-1);

  static bool reduceCFL, resetCFL, canIncrease;

  for (unsigned short iMesh = 0; iMesh <= config->GetnMGLevels(); iMesh++) {

    /* Store the mean flow, and turbulence solvers more clearly. */

    CSolver *solverFlow = solverContainer[iMesh][FLOW_SOL];
    CSolver *solverTurb = solverContainer[iMesh][TURB_SOL];
    CSolver *solverSpecies = solverContainer[iMesh][SPECIES_SOL];

    /* Compute the reduction factor for CFLs on the coarse levels. */

    if (iMesh == MESH_0) {
      mgFactor[iMesh] = 1.0;
    } else {
      const su2double cflRatio = config->GetCFL(iMesh)/config->GetCFL(iMesh-1);
      mgFactor[iMesh] = mgFactor[iMesh-1]*cflRatio;
    }

    /* Check whether we achieved the requested reduction in the linear
     solver residual within the specified number of linear iterations. */

    su2double linResTurb = 0.0;
    su2double linResSpecies = 0.0;
    if ((iMesh == MESH_0) && solverTurb) linResTurb = solverTurb->GetResLinSolver();
    if ((iMesh == MESH_0) && solverSpecies) linResSpecies = solverSpecies->GetResLinSolver();

    /* Max linear residual between flow and turbulence/species transport. */
    const su2double linRes = max(solverFlow->GetResLinSolver(), max(linResTurb, linResSpecies));

    /* Tolerance limited to an acceptable value. */
    const su2double linTol = max(acceptableLinTol, config->GetLinearSolverError());

    /* Check that we are meeting our nonlinear residual reduction target
     over time so that we do not get stuck in limit cycles, this is done
     on the fine grid and applied to all others. */

    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS
    { /* Only the master thread updates the shared variables. */

    /* Check if we should decrease or if we can increase, the 20% is to avoid flip-flopping. */
    resetCFL = linRes > 0.99;
    unsigned long iter = config->GetMultizoneProblem() ? config->GetOuterIter() : config->GetInnerIter();

    /* only change CFL number when larger than starting iteration */
    reduceCFL = (linRes > 1.2*linTol) && (iter >= startingIter);

    canIncrease = (linRes < linTol) && (iter >= startingIter);

    /* Do not use the residual flip-flop criteria when we are mitigating outliers
     * because the former was never very reliable for large cases where monotonic
     * residual reduction is impossible to achieve. */
    if (!config->OptionIsSet("OUTLIER_MITIGATION_PARAM") && iMesh == MESH_0 && resCount > 0) {
      oldFunc = newFunc;
      if (nonLinResSeries.empty()) nonLinResSeries.resize(resCount,0.0);

      /* Sum the RMS residuals for all equations. */

      newFunc = 0.0;
      unsigned short totalVars = 0;
      for (unsigned short iVar = 0; iVar < solverFlow->GetnVar(); iVar++) {
        newFunc += log10(solverFlow->GetResRMS(iVar));
        ++totalVars;
      }
      if ((iMesh == MESH_0) && solverTurb) {
        for (unsigned short iVar = 0; iVar < solverTurb->GetnVar(); iVar++) {
          newFunc += log10(solverTurb->GetResRMS(iVar));
          ++totalVars;
        }
      }
      if ((iMesh == MESH_0) && solverSpecies) {
        for (unsigned short iVar = 0; iVar < solverSpecies->GetnVar(); iVar++) {
          newFunc += log10(solverSpecies->GetResRMS(iVar));
          ++totalVars;
        }
      }
      newFunc /= totalVars;

      /* Compute the difference in the nonlinear residuals between the
       current and previous iterations, taking care with very low initial
       residuals (due to initialization). */

      if ((config->GetInnerIter() == 1) && (newFunc - oldFunc > 10)) {
        oldFunc = newFunc;
      }
      nonLinResSeries[nonLinResCounter] = newFunc - oldFunc;

      /* Increment the counter, if we hit the max size, then start over. */

      nonLinResCounter++;
      if (nonLinResCounter == resCount) nonLinResCounter = 0;

      /* Detect flip-flop convergence to reduce CFL and large increases
       to reset to minimum value, in that case clear the history. */

      if (config->GetInnerIter() >= resCount) {
        unsigned long signChanges = 0;
        su2double totalChange = 0.0;
        auto prev = nonLinResSeries.front();
        for (const auto& val : nonLinResSeries) {
          totalChange += val;
          signChanges += (prev > 0) ^ (val > 0);
          prev = val;
        }
        reduceCFL |= (signChanges > resCount/4) && (totalChange > -0.5);

        if (totalChange > 2.0) { // orders of magnitude
          resetCFL = true;
          nonLinResCounter = 0;
          for (auto& val : nonLinResSeries) val = 0.0;
        }
      }
    }
    } /* End safe global access, now all threads update the CFL number. */
    END_SU2_OMP_SAFE_GLOBAL_ACCESS

    /* Loop over all points on this grid and apply CFL adaption. */

    su2double myCFLMin = 1e30, myCFLMax = 0.0, myCFLSum = 0.0;
    const su2double cflTurbReduction = config->GetCFLRedCoeffTurb();
    const su2double cflSpeciesReduction = config->GetCFLRedCoeffSpecies();

    SU2_OMP_MASTER
    if ((iMesh == MESH_0) && fullComms) {
      minCFLLocal = 1e30;
      maxCFLLocal = 0.0;
      avgCFLLocal = 0.0;
    }
    END_SU2_OMP_MASTER

    SU2_OMP_FOR_STAT(roundUpDiv(geometry[iMesh]->GetnPointDomain(),omp_get_max_threads()))
    for (unsigned long iPoint = 0; iPoint < geometry[iMesh]->GetnPointDomain(); iPoint++) {

      /* Get the current local flow CFL number at this point. */

      su2double cfl = solverFlow->GetNodes()->GetLocalCFL(iPoint);

      /* Get the current under-relaxation parameters that were computed
       during the previous nonlinear update. If we have a turbulence model,
       take the minimum under-relaxation parameter between the mean flow
       and turbulence systems. */

      su2double underRelaxationFlow = solverFlow->GetNodes()->GetUnderRelaxation(iPoint);
      su2double underRelaxationTurb = 1.0;
      if ((iMesh == MESH_0) && solverTurb)
        underRelaxationTurb = solverTurb->GetNodes()->GetUnderRelaxation(iPoint);
      const su2double underRelaxation = min(underRelaxationFlow,underRelaxationTurb);

      /* If we apply a small under-relaxation parameter for stability,
       then we should reduce the CFL before the next iteration. If we
       are able to add the entire nonlinear update (under-relaxation = 1)
       then we schedule an increase the CFL number for the next iteration. */

      su2double cflFactor = 1.0;
      if (underRelaxation < 0.1 || reduceCFL) {
        cflFactor = cflFactorDecrease;
      } else if ((underRelaxation >= 0.1 && underRelaxation < 1.0) || !canIncrease) {
        cflFactor = 1.0;
      } else {
        cflFactor = cflFactorIncrease;
      }

      /* Check if we are hitting the min or max and adjust. */

      if (cfl*cflFactor <= cflMin) {
        cfl       = cflMin;
        cflFactor = mgFactor[iMesh];
      } else if (cfl*cflFactor >= cflMax) {
        cfl       = cflMax;
        cflFactor = mgFactor[iMesh];
      }

      /* If we detect a stalled nonlinear residual, then force the CFL
       for all points to the minimum temporarily to restart the ramp. */

      if (resetCFL) {
        cfl       = cflMin;
        cflFactor = mgFactor[iMesh];
      }

      /* Apply the adjustment to the CFL and store local values. */

      cfl *= cflFactor;
      solverFlow->GetNodes()->SetLocalCFL(iPoint, cfl);
      if ((iMesh == MESH_0) && solverTurb) {
        solverTurb->GetNodes()->SetLocalCFL(iPoint, cfl * cflTurbReduction);
      }
      if ((iMesh == MESH_0) && solverSpecies) {
        solverSpecies->GetNodes()->SetLocalCFL(iPoint, cfl * cflSpeciesReduction);
      }

      /* Store min and max CFL for reporting on the fine grid. */

      if ((iMesh == MESH_0) && fullComms) {
        myCFLMin = min(cfl,myCFLMin);
        myCFLMax = max(cfl,myCFLMax);
        myCFLSum += cfl;
      }

    }
    END_SU2_OMP_FOR

    /* Reduce the min/max/avg local CFL numbers. */

    if ((iMesh == MESH_0) && fullComms) {
      AtomicMin(myCFLMin, minCFLLocal);
      AtomicMax(myCFLMax, maxCFLLocal);
      AtomicAdd(myCFLSum, avgCFLLocal);

      BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS
      { /* MPI reduction. */
        myCFLMin = minCFLLocal; myCFLMax = maxCFLLocal; myCFLSum = avgCFLLocal;
        SU2_MPI::Allreduce(&myCFLMin, &minCFLLocal, 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());
        SU2_MPI::Allreduce(&myCFLMax, &maxCFLLocal, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
        SU2_MPI::Allreduce(&myCFLSum, &avgCFLLocal, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
        avgCFLLocal /= su2double(geometry[iMesh]->GetGlobalNPointDomain());
      }
      END_SU2_OMP_SAFE_GLOBAL_ACCESS
    }

  }

}

void CSolver::SetResidualRMS(const CGeometry *geometry, const CConfig *config, bool force) {
  SU2_ZONE_SCOPED

  /*--- On coarse levels the reduction is skipped for performance, unless MG_Smooth_EarlyExit
   *    needs it or the caller asks for it. ---*/
  if (!force && geometry->GetMGLevel() != MESH_0 && !config->GetMGOptions().mgSmoothEarlyExit) return;

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {

  /*--- Set the L2 Norm valResidual in all the processors. ---*/

  vector<su2double> rbufRes(nVar * nDim);
  unsigned long globalNPointDomain = 0;

  if (config->GetCommLevel() == COMM_FULL) {

    SU2_MPI::Allreduce(residualRMS.data(), rbufRes.data(), nVar, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    globalNPointDomain = geometry->GetGlobalNPointDomain();
  }
  else {
    /*--- Reduced MPI comms have been requested. Use a local valResidual only. ---*/

    for (unsigned short iVar = 0; iVar < nVar; iVar++) rbufRes[iVar] = residualRMS[iVar];
    globalNPointDomain = geometry->GetnPointDomain();
  }

  for (unsigned short iVar = 0; iVar < nVar; iVar++) {

    if (std::isnan(SU2_TYPE::GetValue(rbufRes[iVar]))) {
      SU2_MPI::Error("SU2 has diverged (NaN detected).", CURRENT_FUNCTION);
    }

    residualRMS[iVar] = max(EPS*EPS, sqrt(rbufRes[iVar]/globalNPointDomain));

    if (log10(GetResRMS(iVar)) > 20.0) {
      SU2_MPI::Error("SU2 has diverged (Residual > 10^20 detected).", CURRENT_FUNCTION);
    }
  }

  /*--- Set the Maximum valResidual in all the processors. ---*/

  if (config->GetCommLevel() == COMM_FULL) {
    SU2_MPI::Allreduce(residualMax.data(), rbufRes.data(), nVar, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
    for (unsigned short iVar = 0; iVar < nVar; iVar++) {
      if (residualMax[iVar] < rbufRes[iVar]) {
        pointMax[iVar] = 0;
        for (unsigned short iDim = 0; iDim < nDim; iDim++) {
          pointMaxCoord(iVar, iDim) = std::numeric_limits<su2double>::lowest();
        }
      }
      residualMax[iVar] = rbufRes[iVar];
    }
    vector<unsigned long> rbufPoint(nVar);
    SU2_MPI::Allreduce(pointMax.data(), rbufPoint.data(), nVar, MPI_UNSIGNED_LONG, MPI_MAX, SU2_MPI::GetComm());
    SU2_MPI::Allreduce(pointMaxCoord.data(), rbufRes.data(), nVar*nDim, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
    pointMax = std::move(rbufPoint);
    for (unsigned short iVar = 0; iVar < nVar * nDim; iVar++) {
      pointMaxCoord.data()[iVar] = rbufRes[iVar];
    }
  }

  /*--- Floor the maximum valResidual like the RMS valResidual above, so an
   *    exactly-zero valResidual (e.g. an inert species at a cold start)
   *    cannot become a nonfinite log10 in screen or history output. ---*/

  for (auto& valResidual : residualMax) valResidual = max(EPS*EPS, valResidual);

  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS
}

void CSolver::SetResidualBGS(const CGeometry *geometry, const CConfig *config) {
  SU2_ZONE_SCOPED

  if (geometry->GetMGLevel() != MESH_0) return;

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {

  /*--- Set the L2 Norm residual in all the processors. ---*/

  vector<su2double> rbufRes(nVar);

  SU2_MPI::Allreduce(residualBGS.data(), rbufRes.data(), nVar, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  const auto globalNPointDomain = geometry->GetGlobalNPointDomain();

  for (unsigned short iVar = 0; iVar < nVar; iVar++) {
    residualBGS[iVar] = max(EPS*EPS, sqrt(rbufRes[iVar]/globalNPointDomain));
  }

  if (config->GetCommLevel() == COMM_FULL) {

    /*--- Set the Maximum residual in all the processors. ---*/

    const unsigned long nProcessor = size;

    su2activematrix rbufResidual(nProcessor,nVar);
    su2matrix<unsigned long> rbufPoint(nProcessor,nVar);
    su2activematrix rbufCoord(nProcessor*nVar, nDim);

    SU2_MPI::Allgather(residualMaxBGS.data(), nVar, MPI_DOUBLE, rbufResidual.data(), nVar, MPI_DOUBLE, SU2_MPI::GetComm());
    SU2_MPI::Allgather(pointMaxBGS.data(), nVar, MPI_UNSIGNED_LONG, rbufPoint.data(), nVar, MPI_UNSIGNED_LONG, SU2_MPI::GetComm());
    SU2_MPI::Allgather(pointMaxCoordBGS.data(), nVar*nDim, MPI_DOUBLE, rbufCoord.data(), nVar*nDim, MPI_DOUBLE, SU2_MPI::GetComm());

    for (unsigned short iVar = 0; iVar < nVar; iVar++) {
      for (auto iProcessor = 0ul; iProcessor < nProcessor; iProcessor++) {
        AddResMaxBGS(iVar, rbufResidual(iProcessor,iVar), rbufPoint(iProcessor,iVar), rbufCoord[iProcessor*nVar+iVar]);
      }
    }
  }

  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS
}

void CSolver::SetRotatingFrameGCL(CGeometry *geometry, const CConfig *config) {
  SU2_ZONE_SCOPED

  /*--- Loop interior points ---*/

  SU2_OMP_FOR_STAT(roundUpDiv(nPointDomain,2*omp_get_max_threads()))
  for (auto iPoint = 0ul; iPoint < nPointDomain; ++iPoint) {

    const su2double* gridVelI = geometry->nodes->GetGridVel(iPoint);
    const su2double* valSolutionI = baseNodes->GetSolution(iPoint);

    for (auto iNeigh = 0u; iNeigh < geometry->nodes->GetnPoint(iPoint); iNeigh++) {

      const auto iEdge = geometry->nodes->GetEdge(iPoint, iNeigh);
      const su2double* normal = geometry->edges->GetNormal(iEdge);

      const auto jPoint = geometry->nodes->GetPoint(iPoint, iNeigh);
      const su2double* gridVelJ = geometry->nodes->GetGridVel(jPoint);

      /*--- Determine whether to consider the normal outward or inward. ---*/
      su2double dir = (iPoint < jPoint)? 0.5 : -0.5;

      su2double flux = 0.0;
      for (auto iDim = 0u; iDim < nDim; iDim++)
        flux += dir*(gridVelI[iDim]+gridVelJ[iDim])*normal[iDim];

      for (auto iVar = 0u; iVar < nVar; iVar++)
        linSysRes(iPoint,iVar) += flux * valSolutionI[iVar];
    }
  }
  END_SU2_OMP_FOR

  /*--- Loop boundary edges ---*/

  for (auto iMarker = 0u; iMarker < geometry->GetnMarker(); iMarker++) {
    if ((config->GetMarkerAllKindBC(iMarker) != INTERNAL_BOUNDARY) &&
        (config->GetMarkerAllKindBC(iMarker) != NEARFIELD_BOUNDARY) &&
        (config->GetMarkerAllKindBC(iMarker) != PERIODIC_BOUNDARY)) {

      SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
      for (auto iVertex = 0u; iVertex < geometry->GetnVertex(iMarker); iVertex++) {

        const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

        /*--- Grid Velocity at each edge point ---*/

        const su2double* gridVel = geometry->nodes->GetGridVel(iPoint);

        /*--- Summed normal components ---*/

        const su2double* normal = geometry->vertex[iMarker][iVertex]->GetNormal();

        su2double flux = GeometryToolbox::DotProduct(nDim, normal, gridVel);

        for (auto iVar = 0u; iVar < nVar; iVar++)
          linSysRes(iPoint,iVar) -= flux * baseNodes->GetSolution(iPoint,iVar);
      }
      END_SU2_OMP_FOR
    }
  }

}

void CSolver::SetAuxVarGradientGG(CGeometry *geometry, const CConfig *config) {
  SU2_ZONE_SCOPED

  const auto& valSolution = baseNodes->GetAuxVar();
  auto& gradient = baseNodes->GetAuxVarGradient();

  ComputeGradientsGreenGauss(this, MpiQuantities::AUXVAR_GRADIENT, PERIODIC_NONE, *geometry,
                             *config, valSolution, 0, baseNodes->GetnAuxVar(), -1, gradient);
}

void CSolver::SetAuxVarGradientLS(CGeometry *geometry, const CConfig *config) {
  SU2_ZONE_SCOPED

  bool weighted = true;
  const auto& valSolution = baseNodes->GetAuxVar();
  auto& gradient = baseNodes->GetAuxVarGradient();
  auto& rmatrix  = baseNodes->GetRmatrix();

  ComputeGradientsLeastSquares(this, MpiQuantities::AUXVAR_GRADIENT, PERIODIC_NONE, *geometry, *config,
                               weighted, valSolution, 0, baseNodes->GetnAuxVar(), -1, gradient, rmatrix);
}

void CSolver::SetSolutionGradientGG(CGeometry *geometry, const CConfig *config, short idxVel, bool reconstruction) {
  SU2_ZONE_SCOPED

  const auto& valSolution = baseNodes->GetSolution();
  auto& gradient = reconstruction? baseNodes->GetGradientReconstruction() : baseNodes->GetGradient();
  const auto comm = reconstruction? MpiQuantities::SOLUTION_GRAD_REC : MpiQuantities::SOLUTION_GRADIENT;
  const auto commPer = reconstruction? PERIODIC_SOL_GG_R : PERIODIC_SOL_GG;
  ComputeGradientsGreenGauss(this, comm, commPer, *geometry, *config, valSolution, 0, nVar, idxVel, gradient);
}

void CSolver::SetSolutionGradientLS(CGeometry *geometry, const CConfig *config, short idxVel, bool reconstruction) {
  SU2_ZONE_SCOPED

  /*--- Set a flag for unweighted or weighted least-squares. ---*/
  bool weighted;
  PeriodicQuantities commPer;

  if (reconstruction) {
    weighted = (config->GetKindGradientMethodRecon() == WEIGHTED_LEAST_SQUARES);
    commPer = weighted? PERIODIC_SOL_LS_R : PERIODIC_SOL_ULS_R;
  }
  else {
    weighted = (config->GetKindGradientMethod() == WEIGHTED_LEAST_SQUARES);
    commPer = weighted? PERIODIC_SOL_LS : PERIODIC_SOL_ULS;
  }

  const auto& valSolution = baseNodes->GetSolution();
  auto& rmatrix = baseNodes->GetRmatrix();
  auto& gradient = reconstruction? baseNodes->GetGradientReconstruction() : baseNodes->GetGradient();
  const auto comm = reconstruction? MpiQuantities::SOLUTION_GRAD_REC : MpiQuantities::SOLUTION_GRADIENT;

  ComputeGradientsLeastSquares(this, comm, commPer, *geometry, *config, weighted, valSolution, 0, nVar, idxVel, gradient, rmatrix);
}

void CSolver::SetUndividedLaplacian(CGeometry *geometry, const CConfig *config) {
  SU2_ZONE_SCOPED

  /*--- Loop domain points. ---*/

  SU2_OMP_FOR_DYN(256)
  for (unsigned long iPoint = 0; iPoint < nPointDomain; ++iPoint) {

    const bool boundaryI = geometry->nodes->GetPhysicalBoundary(iPoint);

    /*--- Initialize. ---*/
    for (unsigned short iVar = 0; iVar < nVar; iVar++)
      baseNodes->SetUndLapl(iPoint, iVar, 0.0);

    /*--- Loop over the neighbors of point i. ---*/
    for (auto jPoint : geometry->nodes->GetPoints(iPoint)) {

      bool boundaryJ = geometry->nodes->GetPhysicalBoundary(jPoint);

      /*--- If iPoint is boundary it only takes contributions from other boundary points. ---*/
      if (boundaryI && !boundaryJ) continue;

      /*--- Add solution differences, with correction for compressible flows which use the enthalpy. ---*/

      for (unsigned short iVar = 0; iVar < nVar; iVar++) {
        su2double delta = baseNodes->GetSolution(jPoint,iVar)-baseNodes->GetSolution(iPoint,iVar);
        baseNodes->AddUndLapl(iPoint, iVar, delta);
      }
    }
  }
  END_SU2_OMP_FOR

  /*--- Correct the Laplacian across any periodic boundaries. ---*/

  for (unsigned short iPeriodic = 1; iPeriodic <= config->GetnMarkerPeriodic()/2; iPeriodic++) {
    InitiatePeriodicComms(geometry, config, iPeriodic, PERIODIC_LAPLACIAN);
    CompletePeriodicComms(geometry, config, iPeriodic, PERIODIC_LAPLACIAN);
  }

  /*--- MPI parallelization ---*/

  InitiateComms(geometry, config, MpiQuantities::UNDIVIDED_LAPLACIAN);
  CompleteComms(geometry, config, MpiQuantities::UNDIVIDED_LAPLACIAN);

}

void CSolver::AddExternalToSolution() {
  SU2_ZONE_SCOPED
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
    baseNodes->AddSolution(iPoint, baseNodes->GetExternal(iPoint));
  }

  baseNodes->AddExternalExtraToSolutionExtra();
}

void CSolver::AddSolutionToExternal() {
  SU2_ZONE_SCOPED
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
    baseNodes->AddExternal(iPoint, baseNodes->GetSolution(iPoint));
  }

  baseNodes->SetExternalExtraToSolutionExtra();
}

void CSolver::UpdateCrossTerm(CConfig *config, su2passivematrix &crossTerm) {
  SU2_ZONE_SCOPED

  /*--- This method is for discrete adjoint solvers and it is used in multi-physics
   *    contexts, "cross_term" is the old value, the new one is in "Solution".
   *    We update "cross_term" and the sum of all cross terms (in "External")
   *    with a fraction of the difference between new and old.
   *    When "alpha" is 1, i.e. no relaxation, we effectively subtract the old
   *    value and add the new one to the total ("External"). ---*/

  vector<su2double> valSolution(nVar);
  passivedouble alpha = SU2_TYPE::GetValue(config->GetAitkenStatRelax());

  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
    for (unsigned short iVar = 0; iVar < nVar; iVar++) {
      passivedouble
      newVal = SU2_TYPE::GetValue(baseNodes->GetSolution(iPoint,iVar)),
      delta = alpha * (newVal - crossTerm(iPoint,iVar));
      /*--- Update cross term. ---*/
      crossTerm(iPoint,iVar) += delta;
      valSolution[iVar] = delta;
    }
    /*--- Update the sum of all cross-terms. ---*/
    baseNodes->AddExternal(iPoint, valSolution.data());
  }
}

void CSolver::SetGridVelGradient(CGeometry *geometry, const CConfig *config) const {
  SU2_ZONE_SCOPED

  /// TODO: No comms needed for this gradient? The Rmatrix should be allocated somewhere.

  const auto& gridVel = geometry->nodes->GetGridVel();
  auto& gridVelGrad = geometry->nodes->GetGridVelGrad();
  auto rmatrix = CVectorOfMatrix(nPoint,nDim,nDim);

  ComputeGradientsLeastSquares(nullptr, MpiQuantities::GRID_VELOCITY, PERIODIC_NONE, *geometry, *config,
                               true, gridVel, 0, nDim, 0, gridVelGrad, rmatrix);
}

void CSolver::SetSolutionLimiter(CGeometry *geometry, const CConfig *config) {
  SU2_ZONE_SCOPED

  const auto kindLimiter = config->GetKindSlopeLimit();
  const auto umusclKappa = config->GetMUSCLKappa();
  const auto& valSolution = baseNodes->GetSolution();
  const auto& gradient = baseNodes->GetGradientReconstruction();
  auto& solMin = baseNodes->GetSolutionMin();
  auto& solMax = baseNodes->GetSolutionMax();
  auto& limiter = baseNodes->GetLimiter();

  ComputeLimiters(kindLimiter, this, MpiQuantities::SOLUTION_LIMITER, PERIODIC_LIM_SOL_1, PERIODIC_LIM_SOL_2,
                  *geometry, *config, 0, nVar, umusclKappa, valSolution, gradient, solMin, solMax, limiter);
}

void CSolver::GaussElimination(su2double** a, su2double* rhs, unsigned short nVar) {
  SU2_ZONE_SCOPED

  short iVar, jVar, kVar;
  su2double weight, aux;

  if (nVar == 1)
    rhs[0] /= a[0][0];
  else {

    /*--- Transform system in Upper Matrix ---*/

    for (iVar = 1; iVar < (short)nVar; iVar++) {
      for (jVar = 0; jVar < iVar; jVar++) {
        weight = a[iVar][jVar]/a[jVar][jVar];
        for (kVar = jVar; kVar < (short)nVar; kVar++)
          a[iVar][kVar] -= weight*a[jVar][kVar];
        rhs[iVar] -= weight*rhs[jVar];
      }
    }

    /*--- Backwards substitution ---*/

    rhs[nVar-1] = rhs[nVar-1]/a[nVar-1][nVar-1];
    for (iVar = (short)nVar-2; iVar >= 0; iVar--) {
      aux = 0;
      for (jVar = iVar+1; jVar < (short)nVar; jVar++)
        aux += a[iVar][jVar]*rhs[jVar];
      rhs[iVar] = (rhs[iVar]-aux)/a[iVar][iVar];
      if (iVar == 0) break;
    }
  }

}

void CSolver::Aeroelastic(CSurfaceMovement *surfaceMovement, CGeometry *geometry, CConfig *config, unsigned long timeIter) {
  SU2_ZONE_SCOPED

  /*--- Variables used for Aeroelastic case ---*/

  su2double cl, cd, cn, ct, cm, cnRot;
  su2double alpha = config->GetAoA()*PI_NUMBER/180.0;
  vector<su2double> structuralSolution(4,0.0); //contains solution(displacements and rates) of typical section wing model.

  unsigned short iMarker, iMarkerMonitoring, monitoring;
  string markerTag, monitoringTag;

  /*--- Loop over markers and find the ones being monitored. ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    monitoring = config->GetMarkerAllMonitoring(iMarker);
    if (monitoring == YES) {

      /*--- Find the particular marker being monitored and get the forces acting on it. ---*/

      for (iMarkerMonitoring = 0; iMarkerMonitoring < config->GetnMarkerMonitoring(); iMarkerMonitoring++) {
        monitoringTag = config->GetMarkerMonitoringTagBound(iMarkerMonitoring);
        markerTag = config->GetMarkerAllTagBound(iMarker);
        if (markerTag == monitoringTag) {

          cl = GetSurfaceCL(iMarkerMonitoring);
          cd = GetSurfaceCD(iMarkerMonitoring);

          /*--- For typical section wing model want the force normal to the airfoil (in the direction of the spring) ---*/
          cn = cl*cos(alpha) + cd*sin(alpha);
          ct = -cl*sin(alpha) + cd*cos(alpha);

          cm = GetSurfaceCMz(iMarkerMonitoring);

          /*--- Calculate forces for the Typical Section Wing Model taking into account rotation ---*/

          /*--- Note that the calculation of the forces and the subsequent displacements ...
           is only correct for the airfoil that starts at the 0 degree position ---*/

          if (config->GetKindGridMovement() == AEROELASTIC_RIGID_MOTION) {
            su2double omega, dt, psi;
            dt = config->GetDeltaUnstTimeND();
            omega  = (config->GetRotationRate(2)/config->GetOmegaRef());
            psi = omega*(dt*timeIter);

            /*--- Correct for the airfoil starting position (This is hardcoded in here) ---*/
            if (monitoringTag == "Airfoil1") {
              psi = psi + 0.0;
            }
            else if (monitoringTag == "Airfoil2") {
              psi = psi + 2.0/3.0*PI_NUMBER;
            }
            else if (monitoringTag == "Airfoil3") {
              psi = psi + 4.0/3.0*PI_NUMBER;
            }
            else
              cout << "WARNING: There is a marker that we are monitoring that doesn't match the values hardcoded above!" << endl;

            cout << monitoringTag << " position " << psi*180.0/PI_NUMBER << " degrees. " << endl;

            cnRot = cn*cos(psi) - ct*sin(psi); //Note the signs are different for accounting for the AOA.
            cn = cnRot;
          }

          /*--- Solve the aeroelastic equations for the particular marker(surface) ---*/

          SolveTypicalSectionWingModel(geometry, cn, cm, config, iMarkerMonitoring, structuralSolution);

          break;
        }
      }

      /*--- Compute the new surface node locations ---*/
      surfaceMovement->AeroelasticDeform(geometry, config, timeIter, iMarker, iMarkerMonitoring, structuralSolution);

    }

  }

}

void CSolver::SetUpTypicalSectionWingModel(vector<vector<su2double> >& phi, vector<su2double>& omega, CConfig *config) {
  SU2_ZONE_SCOPED

  /*--- Retrieve values from the config file ---*/
  su2double wH = config->GetAeroelasticFrequencyPlunge();
  su2double wA = config->GetAeroelasticFrequencyPitch();
  su2double xA = config->GetAeroelasticCGLocation();
  su2double rA = sqrt(config->GetAeroelasticRadiusGyrationSquared());
  su2double w = wH/wA;

  // Mass Matrix
  vector<vector<su2double> > m(2,vector<su2double>(2,0.0));
  m[0][0] = 1;
  m[0][1] = xA;
  m[1][0] = xA;
  m[1][1] = rA*rA;

  // Stiffness Matrix
  //  vector<vector<su2double> > K(2,vector<su2double>(2,0.0));
  //  K[0][0] = (wH/wA)*(wH/wA);
  //  K[0][1] = 0.0;
  //  K[1][0] = 0.0;
  //  K[1][1] = rA*rA;

  /* Eigenvector and Eigenvalue Matrices of the Generalized EigenValue Problem. */

  vector<vector<su2double> > omega2(2,vector<su2double>(2,0.0));
  su2double aux; // auxiliary variable
  aux = sqrt(pow(rA,2)*pow(w,4) - 2*pow(rA,2)*pow(w,2) + pow(rA,2) + 4*pow(xA,2)*pow(w,2));
  phi[0][0] = (rA * (rA - rA*pow(w,2) + aux)) / (2*xA*pow(w, 2));
  phi[0][1] = (rA * (rA - rA*pow(w,2) - aux)) / (2*xA*pow(w, 2));
  phi[1][0] = 1.0;
  phi[1][1] = 1.0;

  omega2[0][0] = (rA * (rA + rA*pow(w,2) - aux)) / (2*(pow(rA, 2) - pow(xA, 2)));
  omega2[0][1] = 0;
  omega2[1][0] = 0;
  omega2[1][1] = (rA * (rA + rA*pow(w,2) + aux)) / (2*(pow(rA, 2) - pow(xA, 2)));

  /* Nondimesionalize the Eigenvectors such that phi'*M*Phi = I and PHI'*K*PHI = Omega */
  // phi'*m*phi = d
  // d^(-1/2)*phi'*m*phi*d^(-1/2) = d^(-1/2)*d^(1/2)*d^(1/2)*d^(-1/2) = I,  d^(-1/2) = inv(sqrt(d))
  // phi = phi*d^(-1/2)

  vector<vector<su2double> > capAux(2,vector<su2double>(2,0.0));
  vector<vector<su2double> > d(2,vector<su2double>(2,0.0));
  // capAux = m*phi
  for (int i=0; i<2; i++) {
    for (int j=0; j<2; j++) {
      capAux[i][j] = 0;
      for (int k=0; k<2; k++) {
        capAux[i][j] += m[i][k]*phi[k][j];
      }
    }
  }

  // d = phi'*capAux
  for (int i=0; i<2; i++) {
    for (int j=0; j<2; j++) {
      d[i][j] = 0;
      for (int k=0; k<2; k++) {
        d[i][j] += phi[k][i]*capAux[k][j]; //PHI transpose
      }
    }
  }

  //Modify the first column
  phi[0][0] = phi[0][0] * 1/sqrt(d[0][0]);
  phi[1][0] = phi[1][0] * 1/sqrt(d[0][0]);
  //Modify the second column
  phi[0][1] = phi[0][1] * 1/sqrt(d[1][1]);
  phi[1][1] = phi[1][1] * 1/sqrt(d[1][1]);

  // Sqrt of the eigenvalues (frequency of vibration of the modes)
  omega[0] = sqrt(omega2[0][0]);
  omega[1] = sqrt(omega2[1][1]);

}

void CSolver::SolveTypicalSectionWingModel(CGeometry *geometry, su2double cl, su2double cm, CConfig *config, unsigned short iMarker, vector<su2double>& displacements) {
  SU2_ZONE_SCOPED

  /*--- The aeroelastic model solved in this routine is the typical section wing model
   The details of the implementation are similar to those found in J.J. Alonso
   "Fully-Implicit Time-Marching Aeroelastic Solutions" 1994. ---*/

  /*--- Retrieve values from the config file ---*/
  su2double wAlpha = config->GetAeroelasticFrequencyPitch();
  su2double vf      = config->GetAeroelasticFlutterSpeedIndex();
  su2double b       = config->GetLengthReynolds()/2.0; // airfoil semichord, Reynolds length is by defaul 1.0
  su2double dt      = config->GetDeltaUnstTimeND();
  dt = dt*wAlpha; //Non-dimensionalize the structural time.

  /*--- Structural Equation damping ---*/
  vector<su2double> xi(2,0.0);

  /*--- Eigenvectors and Eigenvalues of the Generalized EigenValue Problem. ---*/
  vector<vector<su2double> > phi(2,vector<su2double>(2,0.0));   // generalized eigenvectors.
  vector<su2double> w(2,0.0);        // sqrt of the generalized eigenvalues (frequency of vibration of the modes).
  SetUpTypicalSectionWingModel(phi, w, config);

  /*--- Solving the Decoupled Aeroelastic Problem with second order time discretization Eq (9) ---*/

  /*--- Solution variables description. //x[j][i], j-entry, i-equation. // Time (n+1)->np1, n->n, (n-1)->n1 ---*/
  vector<vector<su2double> > xNp1(2,vector<su2double>(2,0.0));

  /*--- Values from previous movement of spring at true time step n+1
   We use this values because we are solving for delta changes not absolute changes ---*/
  vector<vector<su2double> > xNp1Old = config->GetAeroelasticNp1(iMarker);

  /*--- Values at previous timesteps. ---*/
  vector<vector<su2double> > xN = config->GetAeroelasticN(iMarker);
  vector<vector<su2double> > xN1 = config->GetAeroelasticN1(iMarker);

  /*--- Set up of variables used to solve the structural problem. ---*/
  vector<su2double> fTilde(2,0.0);
  vector<vector<su2double> > aInv(2,vector<su2double>(2,0.0));
  su2double detA;
  su2double s1, s2;
  vector<su2double> rhs(2,0.0); //right hand side
  vector<su2double> eta(2,0.0);
  vector<su2double> etaDot(2,0.0);

  /*--- Forcing Term ---*/
  su2double cons = vf*vf/PI_NUMBER;
  vector<su2double> f(2,0.0);
  f[0] = cons*(-cl);
  f[1] = cons*(2*-cm);

  //fTilde = phi'*f
  for (int i=0; i<2; i++) {
    fTilde[i] = 0;
    for (int k=0; k<2; k++) {
      fTilde[i] += phi[k][i]*f[k]; //PHI transpose
    }
  }

  /*--- solve each decoupled equation (The inverse of the 2x2 matrix is provided) ---*/
  for (int i=0; i<2; i++) {
    /* Matrix Inverse */
    detA = 9.0/(4.0*dt*dt) + 3*w[i]*xi[i]/(dt) + w[i]*w[i];
    aInv[0][0] = 1/detA * (3/(2.0*dt) + 2*xi[i]*w[i]);
    aInv[0][1] = 1/detA * 1;
    aInv[1][0] = 1/detA * -w[i]*w[i];
    aInv[1][1] = 1/detA * 3/(2.0*dt);

    /* Source Terms from previous iterations */
    s1 = (-4*xN[0][i] + xN1[0][i])/(2.0*dt);
    s2 = (-4*xN[1][i] + xN1[1][i])/(2.0*dt);

    /* Problem Right Hand Side */
    rhs[0] = -s1;
    rhs[1] = fTilde[i]-s2;

    /* Solve the equations */
    xNp1[0][i] = aInv[0][0]*rhs[0] + aInv[0][1]*rhs[1];
    xNp1[1][i] = aInv[1][0]*rhs[0] + aInv[1][1]*rhs[1];

    eta[i] = xNp1[0][i]-xNp1Old[0][i];  // For displacements, the change(deltas) is used.
    etaDot[i] = xNp1[1][i]; // For velocities, absolute values are used.
  }

  /*--- Transform back from the generalized coordinates to get the actual displacements in plunge and pitch  q = phi*eta ---*/
  vector<su2double> q(2,0.0);
  vector<su2double> qDot(2,0.0);
  for (int i=0; i<2; i++) {
    q[i] = 0;
    qDot[i] = 0;
    for (int k=0; k<2; k++) {
      q[i] += phi[i][k]*eta[k];
      qDot[i] += phi[i][k]*etaDot[k];
    }
  }

  su2double dh = b*q[0];
  su2double dalpha = q[1];

  su2double hDot = wAlpha*b*qDot[0];  //The w_a brings it back to actual time.
  su2double alphaDot = wAlpha*qDot[1];

  /*--- Set the solution of the structural equations ---*/
  displacements[0] = dh;
  displacements[1] = dalpha;
  displacements[2] = hDot;
  displacements[3] = alphaDot;

  /*--- Calculate the total plunge and total pitch displacements for the unsteady step by summing the displacement at each sudo time step ---*/
  su2double pitch, plunge;
  pitch = config->GetAeroelasticPitch(iMarker);
  plunge = config->GetAeroelasticPlunge(iMarker);

  config->SetAeroelasticPitch(iMarker , pitch+dalpha);
  config->SetAeroelasticPlunge(iMarker , plunge+dh/b);

  /*--- Set the Aeroelastic solution at time n+1. This gets update every sudo time step
   and after convering the sudo time step the solution at n+1 get moved to the solution at n
   in SetDualTime_Solver method ---*/

  config->SetAeroelasticNp1(iMarker, xNp1);

}

void CSolver::RestartOldGeometry(CGeometry *geometry, CConfig *config) const {
  SU2_ZONE_SCOPED

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {

  /*--- This function is intended for dual time simulations ---*/

  int unstRestartIter;
  ifstream restartFileN;

  string filename = config->GetSolutionFileName();
  string filenameN;

  /*--- Auxiliary vector for storing the coordinates ---*/
  su2double coord[3] = {0.0};

  /*--- Variables for reading the restart files ---*/
  string textLine;
  long iPointLocal;
  unsigned long iPointGlobalLocal = 0, iPointGlobal = 0;

  /*--- First, we load the restart file for time n ---*/

  /*-------------------------------------------------------------------------------------------*/

  /*--- Modify file name for an unsteady restart ---*/
  if (config->GetRestart()) unstRestartIter = SU2_TYPE::Int(config->GetRestartIter())-1;
  else unstRestartIter = SU2_TYPE::Int(config->GetUnstAdjointIter())-1;
  filenameN = config->GetFilename(filename, ".csv", unstRestartIter);

  /*--- Open the restart file, throw an error if this fails. ---*/

  restartFileN.open(filenameN.data(), ios::in);
  if (restartFileN.fail()) {
    SU2_MPI::Error(string("There is no flow restart file ") + filenameN, CURRENT_FUNCTION);
  }

  /*--- First, set all indices to a negative value by default, and Global n indices to 0 ---*/
  iPointGlobalLocal = 0; iPointGlobal = 0;

  /*--- Read all lines in the restart file ---*/
  /*--- The first line is the header ---*/

  getline (restartFileN, textLine);

  for (iPointGlobal = 0; iPointGlobal < geometry->GetGlobalNPointDomain(); iPointGlobal++ ) {

    getline (restartFileN, textLine);

    vector<string> pointLine = PrintingToolbox::Split(textLine, ',');

    /*--- Retrieve local index. If this node from the restart file lives
     on the current processor, we will load and instantiate the vars. ---*/

    iPointLocal = geometry->GetGlobalToLocalPoint(iPointGlobal);

    if (iPointLocal > -1) {

      coord[0] = PrintingToolbox::stod(pointLine[1]);
      coord[1] = PrintingToolbox::stod(pointLine[2]);
      if (nDim == 3){
        coord[2] = PrintingToolbox::stod(pointLine[3]);
      }
      geometry->nodes->SetCoordN(iPointLocal, coord);

      iPointGlobalLocal++;
    }
  }

  /*--- Detect a wrong solution file ---*/

  if (iPointGlobalLocal < geometry->GetnPointDomain()) {
    SU2_MPI::Error(string("The solution file ") + filename + string(" doesn't match with the mesh file!\n") +
                   string("It could be empty lines at the end of the file."), CURRENT_FUNCTION);
  }

  /*--- Close the restart file ---*/

  restartFileN.close();

  /*-------------------------------------------------------------------------------------------*/
  /*-------------------------------------------------------------------------------------------*/

  /*--- Now, we load the restart file for time n-1, if the simulation is 2nd Order ---*/

  if (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND) {

    ifstream restartFileN1;
    string filenameN1;

    /*--- Modify file name for an unsteady restart ---*/
    if (config->GetRestart()) unstRestartIter = SU2_TYPE::Int(config->GetRestartIter())-2;
    else unstRestartIter = SU2_TYPE::Int(config->GetUnstAdjointIter())-2;
    filenameN1 = config->GetFilename(filename, ".csv", unstRestartIter);

    /*--- Open the restart file, throw an error if this fails. ---*/

    restartFileN1.open(filenameN1.data(), ios::in);
    if (restartFileN1.fail()) {
        SU2_MPI::Error(string("There is no flow restart file ") + filenameN1, CURRENT_FUNCTION);

    }

    /*--- First, set all indices to a negative value by default, and Global n indices to 0 ---*/
    iPointGlobalLocal = 0; iPointGlobal = 0;

    /*--- Read all lines in the restart file ---*/
    /*--- The first line is the header ---*/

    getline (restartFileN1, textLine);

    for (iPointGlobal = 0; iPointGlobal < geometry->GetGlobalNPointDomain(); iPointGlobal++ ) {

      getline (restartFileN1, textLine);

      vector<string> pointLine = PrintingToolbox::Split(textLine, ',');

      /*--- Retrieve local index. If this node from the restart file lives
       on the current processor, we will load and instantiate the vars. ---*/

      iPointLocal = geometry->GetGlobalToLocalPoint(iPointGlobal);

      if (iPointLocal > -1) {

        coord[0] = PrintingToolbox::stod(pointLine[1]);
        coord[1] = PrintingToolbox::stod(pointLine[2]);
        if (nDim == 3){
          coord[2] = PrintingToolbox::stod(pointLine[3]);
        }

        geometry->nodes->SetCoordN1(iPointLocal, coord);

        iPointGlobalLocal++;
      }

    }

    /*--- Detect a wrong solution file ---*/

    if (iPointGlobalLocal < geometry->GetnPointDomain()) {
      SU2_MPI::Error(string("The solution file ") + filename + string(" doesn't match with the mesh file!\n") +
                     string("It could be empty lines at the end of the file."), CURRENT_FUNCTION);
    }

    /*--- Close the restart file ---*/

    restartFileN1.close();

  }

  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  /*--- It's necessary to communicate this information ---*/

  geometry->InitiateComms(geometry, config, MpiQuantities::COORDINATES_OLD);
  geometry->CompleteComms(geometry, config, MpiQuantities::COORDINATES_OLD);

}

void CSolver::ReadSU2RestartASCII(CGeometry *geometry, const CConfig *config, string filename) {
  SU2_ZONE_SCOPED

  ifstream restartFile;
  string textLine, tag;
  unsigned short iVar;
  long iPointLocal = 0; unsigned long iPointGlobal = 0;
  int counter = 0;
  fields.clear();

  restartVars.resize(5);

  string errorString = "Note: ASCII restart files must be in CSV format since v7.0.\n"
                        "Check https://su2code.github.io/docs/Guide-to-v7 for more information.";

  /*--- First, check that this is not a binary restart file. ---*/

  char fname[100];
  strcpy(fname, filename.c_str());
  int magicNumber;

#ifndef HAVE_MPI

  /*--- Serial binary input. ---*/

  FILE *fhw;
  fhw = fopen(fname,"rb");
  size_t ret;

  /*--- Error check for opening the file. ---*/

  if (!fhw) {
    SU2_MPI::Error(string("Unable to open SU2 restart file ") + fname, CURRENT_FUNCTION);
  }

  /*--- Attempt to read the first int, which should be our magic number. ---*/

  ret = fread(&magicNumber, sizeof(int), 1, fhw);
  if (ret != 1) {
    SU2_MPI::Error("Error reading restart file.", CURRENT_FUNCTION);
  }

  /*--- Check that this is an SU2 binary file. SU2 binary files
   have the hex representation of "SU2" as the first int in the file. ---*/

  if (magicNumber == SU2_RESTART_MAGIC_NUMBER) {
    SU2_MPI::Error(string("File ") + string(fname) + string(" is a binary SU2 restart file, expected ASCII.\n") +
                   string("SU2 reads/writes binary restart files by default.\n") +
                   string("Note that backward compatibility for ASCII restart files is\n") +
                   string("possible with the READ_BINARY_RESTART option."), CURRENT_FUNCTION);
  }

  fclose(fhw);

#else

  /*--- Parallel binary input using MPI I/O. ---*/

  MPI_File fhw;
  int ierr;

  /*--- All ranks open the file using MPI. ---*/

  ierr = MPI_File_open(SU2_MPI::GetComm(), fname, MPI_MODE_RDONLY, MPI_INFO_NULL, &fhw);

  /*--- Error check opening the file. ---*/

  if (ierr) {
    SU2_MPI::Error(string("SU2 ASCII restart file ") + string(fname) + string(" not found.\n") + errorString,
                   CURRENT_FUNCTION);
  }

  /*--- Have the master attempt to read the magic number. ---*/

  if (rank == MASTER_NODE)
    MPI_File_read(fhw, &magicNumber, 1, MPI_INT, MPI_STATUS_IGNORE);

  /*--- Broadcast the number of variables to all procs and store clearly. ---*/

  SU2_MPI::Bcast(&magicNumber, 1, MPI_INT, MASTER_NODE, SU2_MPI::GetComm());

  /*--- Check that this is an SU2 binary file. SU2 binary files
   have the hex representation of "SU2" as the first int in the file. ---*/

  if (magicNumber == SU2_RESTART_MAGIC_NUMBER) {
    SU2_MPI::Error(string("File ") + string(fname) + string(" is a binary SU2 restart file, expected ASCII.\n") +
                   string("SU2 reads/writes binary restart files by default.\n") +
                   string("Note that backward compatibility for ASCII restart files is\n") +
                   string("possible with the READ_BINARY_RESTART option."), CURRENT_FUNCTION);
  }

  MPI_File_close(&fhw);

#endif

  /*--- Open the restart file ---*/

  restartFile.open(filename.data(), ios::in);

  /*--- In case there is no restart file ---*/

  if (restartFile.fail()) {
    SU2_MPI::Error(string("SU2 ASCII restart file ") + string(fname) + string(" not found.\n") + errorString,
                   CURRENT_FUNCTION);
  }

  /*--- Identify the number of fields (and names) in the restart file ---*/

  getline (restartFile, textLine);

  char delimiter = ',';
  fields = PrintingToolbox::Split(textLine, delimiter);

  if (fields.size() <= 1) {
    SU2_MPI::Error(string("Restart file does not seem to be a CSV file.\n") + errorString, CURRENT_FUNCTION);
  }

  for (unsigned short iField = 0; iField < fields.size(); iField++){
    PrintingToolbox::Trim(fields[iField]);
  }

  /*--- Set the number of variables, one per field in the
   restart file (without including the PointID) ---*/

  restartVars[1] = (int)fields.size() - 1;

  /*--- Allocate memory for the restart data. ---*/

  restartData.resize(restartVars[1]*geometry->GetnPointDomain());

  /*--- Read all lines in the restart file and extract data. ---*/

  for (iPointGlobal = 0; iPointGlobal < geometry->GetGlobalNPointDomain(); iPointGlobal++) {

    if (!getline (restartFile, textLine)) break;

    /*--- Retrieve local index. If this node from the restart file lives
     on the current processor, we will load and instantiate the vars. ---*/

    iPointLocal = geometry->GetGlobalToLocalPoint(iPointGlobal);

    if (iPointLocal > -1) {

      vector<string> pointLine = PrintingToolbox::Split(textLine, delimiter);

      /*--- Store the solution (starting with node coordinates) --*/

      for (iVar = 0; iVar < restartVars[1]; iVar++)
        restartData[counter*restartVars[1] + iVar] = SU2_TYPE::GetValue(PrintingToolbox::stod(pointLine[iVar+1]));

      /*--- Increment our local point counter. ---*/

      counter++;

    }
  }

  if (iPointGlobal != geometry->GetGlobalNPointDomain())
    SU2_MPI::Error("The solution file does not match the mesh, currently only binary files can be interpolated.",
                   CURRENT_FUNCTION);

}

void CSolver::ReadSU2RestartBinary(CGeometry *geometry, const CConfig *config, string filename) {
  SU2_ZONE_SCOPED

  char strBuf[CGNS_STRING_SIZE], fname[100];
  strcpy(fname, filename.c_str());
  const int nRestartVars = SU2_RESTART_HEADER_SIZE;
  restartVars.resize(nRestartVars);
  fields.clear();

#ifndef HAVE_MPI

  /*--- Serial binary input. ---*/

  FILE *fhw;
  fhw = fopen(fname,"rb");
  size_t ret;

  /*--- Error check for opening the file. ---*/

  if (!fhw) {
    SU2_MPI::Error(string("Unable to open SU2 restart file ") + string(fname), CURRENT_FUNCTION);
  }

  /*--- First, read the number of variables and points. ---*/

  ret = fread(restartVars.data(), sizeof(int), nRestartVars, fhw);
  if (ret != (unsigned long)nRestartVars) {
    SU2_MPI::Error("Error reading restart file.", CURRENT_FUNCTION);
  }

  /*--- Check that this is an SU2 binary file. SU2 binary files
   have the hex representation of "SU2" as the first int in the file. ---*/

  if (restartVars[0] != SU2_RESTART_MAGIC_NUMBER) {
    SU2_MPI::Error(string("File ") + string(fname) + string(" is not a binary SU2 restart file.\n") +
                   string("SU2 reads/writes binary restart files by default.\n") +
                   string("Note that backward compatibility for ASCII restart files is\n") +
                   string("possible with the READ_BINARY_RESTART option."), CURRENT_FUNCTION);
  }

  /*--- Store the number of fields and points to be read for clarity. The file may
   have been written by a build of different precision, in which case the data needs
   to be converted after reading it. ---*/

  const unsigned long nFields = restartVars[1];
  const unsigned long nPointFile = restartVars[2];
  const int scalarSize = GetSU2BinaryScalarSize(restartVars[SU2_RESTART_PRECISION_IDX]);

  /*--- Read the variable names from the file. Note that we are adopting a
   fixed length of 33 for the string length to match with CGNS. This is
   needed for when we read the strings later. We pad the beginning of the
   variable string vector with the Point_ID tag that wasn't written. ---*/

  fields.push_back("Point_ID");
  for (auto iVar = 0u; iVar < nFields; iVar++) {
    ret = fread(strBuf, sizeof(char), CGNS_STRING_SIZE, fhw);
    if (ret != (unsigned long)CGNS_STRING_SIZE) {
      SU2_MPI::Error("Error reading restart file.", CURRENT_FUNCTION);
    }
    fields.push_back(strBuf);
  }

  /*--- For now, create a temp 1D buffer to read the data from file. ---*/

  restartData.resize(nFields*nPointFile);

  /*--- Read in the data for the restart at all local points. ---*/

  if (scalarSize == static_cast<int>(sizeof(passivedouble))) {
    ret = fread(restartData.data(), scalarSize, nFields*nPointFile, fhw);
  } else {
    vector<char> buffer(nFields*nPointFile*scalarSize);
    ret = fread(buffer.data(), scalarSize, nFields*nPointFile, fhw);
    SU2BinaryDataToPassive(buffer.data(), scalarSize, nFields*nPointFile, restartData.data());
  }
  if (ret != nFields*nPointFile) {
    SU2_MPI::Error("Error reading restart file.", CURRENT_FUNCTION);
  }

  /*--- Close the file. ---*/

  fclose(fhw);

#else

  /*--- Parallel binary input using MPI I/O. ---*/

  MPI_File fhw;
  SU2_MPI::Status status;
  MPI_Datatype etype, filetype;
  MPI_Offset disp;

  /*--- All ranks open the file using MPI. ---*/

  int ierr = MPI_File_open(SU2_MPI::GetComm(), fname, MPI_MODE_RDONLY, MPI_INFO_NULL, &fhw);

  if (ierr) SU2_MPI::Error(string("Unable to open SU2 restart file ") + string(fname), CURRENT_FUNCTION);

  /*--- First, read the number of variables and points (i.e., cols and rows),
   which we will need in order to read the file later. Also, read the
   variable string names here. Only the master rank reads the header. ---*/

  if (rank == MASTER_NODE)
    MPI_File_read(fhw, restartVars.data(), nRestartVars, MPI_INT, MPI_STATUS_IGNORE);

  /*--- Broadcast the number of variables to all procs and store clearly. ---*/

  SU2_MPI::Bcast(restartVars.data(), nRestartVars, MPI_INT, MASTER_NODE, SU2_MPI::GetComm());

  /*--- Check that this is an SU2 binary file. SU2 binary files
   have the hex representation of "SU2" as the first int in the file. ---*/

  if (restartVars[0] != SU2_RESTART_MAGIC_NUMBER) {
    SU2_MPI::Error(string("File ") + string(fname) + string(" is not a binary SU2 restart file.\n") +
                   string("SU2 reads/writes binary restart files by default.\n") +
                   string("Note that backward compatibility for ASCII restart files is\n") +
                   string("possible with the READ_BINARY_RESTART option."), CURRENT_FUNCTION);
  }

  /*--- Store the number of fields and points to be read for clarity. The file may
   have been written by a build of different precision, in which case the data needs
   to be converted after reading it. ---*/

  const unsigned long nFields = restartVars[1];
  const unsigned long nPointFile = restartVars[2];
  const int scalarSize = GetSU2BinaryScalarSize(restartVars[SU2_RESTART_PRECISION_IDX]);

  /*--- Read the variable names from the file. Note that we are adopting a
   fixed length of 33 for the string length to match with CGNS. This is
   needed for when we read the strings later. ---*/

  char *mpiStrBuf = new char[nFields*CGNS_STRING_SIZE];
  if (rank == MASTER_NODE) {
    disp = nRestartVars*sizeof(int);
    MPI_File_read_at(fhw, disp, mpiStrBuf, nFields*CGNS_STRING_SIZE,
                     MPI_CHAR, MPI_STATUS_IGNORE);
  }

  /*--- Broadcast the string names of the variables. ---*/

  SU2_MPI::Bcast(mpiStrBuf, nFields*CGNS_STRING_SIZE, MPI_CHAR,
                 MASTER_NODE, SU2_MPI::GetComm());

  /*--- Now parse the string names and load into the config class in case
   we need them for writing visualization files (SU2_SOL). ---*/

  fields.emplace_back("Point_ID");
  for (auto iVar = 0u; iVar < nFields; iVar++) {
    const auto index = iVar*CGNS_STRING_SIZE;
    string fieldBuf("\"");
    for (int iChar = 0; iChar < CGNS_STRING_SIZE; iChar++) {
      strBuf[iChar] = mpiStrBuf[index + iChar];
    }
    fieldBuf.append(strBuf);
    fieldBuf.append("\"");
    fields.emplace_back(fieldBuf.c_str());
  }

  /*--- Free string buffer memory. ---*/

  delete [] mpiStrBuf;

  /*--- The data portion of the file holds scalars of the precision recorded in the
   header, which is not necessarily that of this build. Describe them as opaque
   blocks of bytes so that the file views do not depend on the build precision. ---*/

  MPI_Type_contiguous(scalarSize, MPI_BYTE, &etype);
  MPI_Type_commit(&etype);

  /*--- We need to ignore the 4 ints describing the nVar_Restart and nPoints,
   along with the string names of the variables. ---*/

  disp = nRestartVars*sizeof(int) + CGNS_STRING_SIZE*nFields*sizeof(char);

  /*--- Define a derived datatype for this rank's set of non-contiguous data
   that will be placed in the restart. Here, we are collecting each one of the
   points which are distributed throughout the file in blocks of nVar_Restart data. ---*/

  int nBlock;
  int *blocklen = nullptr;
  MPI_Aint *displace = nullptr;

  if (nPointFile == geometry->GetGlobalNPointDomain() ||
      config->GetKindSU2() == Su2Component::SU2_SOL) {
    /*--- No interpolation, each rank reads the indices it needs. ---*/
    nBlock = geometry->GetnPointDomain();

    blocklen = new int[nBlock];
    displace = new MPI_Aint[nBlock];
    int counter = 0;
    for (auto iPointGlobal = 0ul; iPointGlobal < geometry->GetGlobalNPointDomain(); ++iPointGlobal) {
      if (geometry->GetGlobalToLocalPoint(iPointGlobal) > -1) {
        blocklen[counter] = nFields;
        displace[counter] = iPointGlobal*nFields*scalarSize;
        counter++;
      }
    }
  }
  else {
    /*--- Interpolation required, read large blocks of data. ---*/
    nBlock = 1;

    blocklen = new int[nBlock];
    displace = new MPI_Aint[nBlock];

    const auto partitioner = CLinearPartitioner(nPointFile,0);

    blocklen[0] = nFields*partitioner.GetSizeOnRank(rank);
    displace[0] = nFields*partitioner.GetFirstIndexOnRank(rank)*scalarSize;
  }

  MPI_Type_create_hindexed(nBlock, blocklen, displace, etype, &filetype);
  MPI_Type_commit(&filetype);

  /*--- Set the view for the MPI file write, i.e., describe the location in
   the file that this rank "sees" for writing its piece of the restart file. ---*/

  MPI_File_set_view(fhw, disp, etype, filetype, (char*)"native", MPI_INFO_NULL);

  /*--- For now, create a temp 1D buffer to read the data from file. ---*/

  const int bufSize = nBlock*blocklen[0];
  restartData.resize(bufSize);

  /*--- Collective call for all ranks to read from their view simultaneously,
   converting the data if the file precision does not match this build. ---*/

  if (scalarSize == static_cast<int>(sizeof(passivedouble))) {
    MPI_File_read_all(fhw, restartData.data(), bufSize, etype, &status);
  } else {
    vector<char> buffer(static_cast<unsigned long>(bufSize)*scalarSize);
    MPI_File_read_all(fhw, buffer.data(), bufSize, etype, &status);
    SU2BinaryDataToPassive(buffer.data(), scalarSize, bufSize, restartData.data());
  }

  /*--- All ranks close the file after writing. ---*/

  MPI_File_close(&fhw);

  /*--- Free the derived datatypes and release temp memory. ---*/

  MPI_Type_free(&filetype);
  MPI_Type_free(&etype);

  delete [] blocklen;
  delete [] displace;

#endif

  if (nPointFile != geometry->GetGlobalNPointDomain() &&
      config->GetKindSU2() != Su2Component::SU2_SOL) {
    InterpolateRestartData(geometry, config);
  }
}

void CSolver::InterpolateRestartData(const CGeometry *geometry, const CConfig *config) {
  SU2_ZONE_SCOPED

  if (geometry->GetGlobalNPointDomain() == 0) return;

  if (size != SINGLE_NODE && size % 2)
    SU2_MPI::Error("Number of ranks must be multiple of 2.", CURRENT_FUNCTION);

  if (config->GetFEMSolver())
    SU2_MPI::Error("Cannot interpolate the restart file for FEM problems.", CURRENT_FUNCTION);

  /* Challenges:
   *  - Do not use too much memory by gathering the restart data in all ranks.
   *  - Do not repeat too many computations in all ranks.
   * Solution?:
   *  - Build a local ADT for the domain points (not the restart points).
   *  - Find the closest target point for each donor, which does not match all targets.
   *  - "Diffuse" the data to neighbor points.
   *  Complexity is approx. Nlt + (Nlt + Nd) log(Nlt) where Nlt is the LOCAL number
   *  of target points and Nd the TOTAL number of donors. */

  const unsigned long nFields = restartVars[1];
  const unsigned long nPointFile = restartVars[2];
  const auto t0 = SU2_MPI::Wtime();
  int nRecurse = 0;
  const int maxNRecurse = 128;

  if (rank == MASTER_NODE) {
    cout << "\nThe number of points in the restart file (" << nPointFile << ") does not match "
            "the mesh (" << geometry->GetGlobalNPointDomain() << ").\n"
            "A recursive nearest neighbor interpolation will be performed." << endl;
  }

  su2activematrix localVars(nPointDomain, nFields);
  localVars = su2double(0.0);
  {
  su2vector<uint8_t> isMapped(nPoint);
  isMapped = false;

  /*--- ADT of local target points. ---*/
  {
  const auto& coord = geometry->nodes->GetCoord();
  vector<unsigned long> index(nPointDomain);
  iota(index.begin(), index.end(), 0ul);

  CADTPointsOnlyClass adt(nDim, nPointDomain, coord.data(), index.data(), false);
  vector<unsigned long>().swap(index);

  /*--- Copy local donor restart data, which will circulate over all ranks. ---*/

  const auto partitioner = CLinearPartitioner(nPointFile,0);

  unsigned long nPointDonorMax = 0;
  for (int i=0; i<size; ++i)
    nPointDonorMax = max(nPointDonorMax, partitioner.GetSizeOnRank(i));

  su2activematrix sendBuf(nPointDonorMax, nFields);

  for (auto iPoint = 0ul; iPoint < nPointDonorMax; ++iPoint) {
    const auto iPointDonor = min(iPoint,partitioner.GetSizeOnRank(rank)-1ul);
    for (auto iVar = 0ul; iVar < nFields; ++iVar)
      sendBuf(iPoint,iVar) = restartData[iPointDonor*nFields+iVar];
  }

  restartData = decltype(restartData){};

  /*--- Make room to receive donor data from other ranks, and to map it to target points. ---*/

  su2activematrix donorVars(nPointDonorMax, nFields);
  vector<su2double> donorDist(nPointDomain, 1e12);

  /*--- Circle over all ranks. ---*/

  const int dst = (rank+1) % size; // send to next
  const int src = (rank-1+size) % size; // receive from prev.
  const int count = sendBuf.size();

  for (int iStep = 0; iStep < size; ++iStep) {

    swap(sendBuf, donorVars);

    if (iStep) {
      /*--- Odd ranks send and then receive, and vice versa. ---*/
      if (rank%2) SU2_MPI::Send(sendBuf.data(), count, MPI_DOUBLE, dst, 0, SU2_MPI::GetComm());
      else SU2_MPI::Recv(donorVars.data(), count, MPI_DOUBLE, src, 0, SU2_MPI::GetComm(), MPI_STATUS_IGNORE);

      if (rank%2==0) SU2_MPI::Send(sendBuf.data(), count, MPI_DOUBLE, dst, 0, SU2_MPI::GetComm());
      else SU2_MPI::Recv(donorVars.data(), count, MPI_DOUBLE, src, 0, SU2_MPI::GetComm(), MPI_STATUS_IGNORE);
    }

    /*--- Find the closest target for each donor. ---*/

    vector<su2double> targetDist(donorVars.rows());
    vector<unsigned long> iTarget(donorVars.rows());

    SU2_OMP_PARALLEL_(for schedule(dynamic,4*OMP_MIN_SIZE))
    for (auto iDonor = 0ul; iDonor < donorVars.rows(); ++iDonor) {
      int r=0;
      adt.DetermineNearestNode(donorVars[iDonor], targetDist[iDonor], iTarget[iDonor], r);
    }
    END_SU2_OMP_PARALLEL

    /*--- Keep the closest donor for each target (this is separate for OpenMP). ---*/

    for (auto iDonor = 0ul; iDonor < donorVars.rows(); ++iDonor) {
      const auto iPoint = iTarget[iDonor];
      const auto dist = targetDist[iDonor];

      if (dist < donorDist[iPoint]) {
        donorDist[iPoint] = dist;
        isMapped[iPoint] = true;
        for (auto iVar = 0ul; iVar < donorVars.cols(); ++iVar)
          localVars(iPoint,iVar) = donorVars(iDonor,iVar);
      }
    }
  }
  } // everything goes out of scope except "localVars" and "isMapped"

  /*--- Recursively diffuse the nearest neighbor data. ---*/

  auto nDonor = isMapped;
  bool done = false;

  SU2_OMP_PARALLEL
  while (!done && nRecurse < maxNRecurse) {
    SU2_OMP_FOR_DYN(roundUpDiv(nPointDomain,2*omp_get_num_threads()))
    for (auto iPoint = 0ul; iPoint < nPointDomain; ++iPoint) {
      /*--- Do not change points that are already interpolated. ---*/
      if (isMapped[iPoint]) continue;

      /*--- Boundaries to boundaries and domain to domain. ---*/
      const bool boundaryI = geometry->nodes->GetSolidBoundary(iPoint);

      for (const auto jPoint : geometry->nodes->GetPoints(iPoint)) {
        if (!isMapped[jPoint]) continue;
        /*--- Take data from anywhere if we are looping too many times. ---*/
        if (boundaryI != geometry->nodes->GetSolidBoundary(jPoint) && nRecurse < 8) continue;

        nDonor[iPoint]++;

        for (auto iVar = 0ul; iVar < localVars.cols(); ++iVar)
          localVars(iPoint,iVar) += localVars(jPoint,iVar);
      }

      if (nDonor[iPoint] > 0) {
        for (auto iVar = 0ul; iVar < localVars.cols(); ++iVar)
          localVars(iPoint,iVar) /= nDonor[iPoint];
        nDonor[iPoint] = true;
      }
    }
    END_SU2_OMP_FOR

    /*--- Repeat while all points are not mapped. ---*/

    SU2_OMP_MASTER {
      done = true;
      ++nRecurse;
    }
    END_SU2_OMP_MASTER

    bool myDone = true;

    SU2_OMP_FOR_STAT(16*OMP_MIN_SIZE)
    for (auto iPoint = 0ul; iPoint < nPointDomain; ++iPoint) {
      isMapped[iPoint] = nDonor[iPoint];
      myDone &= nDonor[iPoint];
    }
    END_SU2_OMP_FOR

    SU2_OMP_ATOMIC
    done &= myDone;

    SU2_OMP_BARRIER
  }
  END_SU2_OMP_PARALLEL

  } // everything goes out of scope except "localVars"

  if (nRecurse == maxNRecurse) {
    SU2_MPI::Error("Limit number of recursions reached, the meshes may be too different.", CURRENT_FUNCTION);
  }

  /*--- Move to Restart_Data in ascending order of global index, which is how a matching restart would have been read. ---*/

  restartData.resize(nPointDomain*nFields);
  restartVars[2] = nPointDomain;

  int counter = 0;
  for (auto iPointGlobal = 0ul; iPointGlobal < geometry->GetGlobalNPointDomain(); ++iPointGlobal) {
    const auto iPoint = geometry->GetGlobalToLocalPoint(iPointGlobal);
    if (iPoint >= 0) {
      for (auto iVar = 0ul; iVar < nFields; ++iVar)
        restartData[counter*nFields+iVar] = SU2_TYPE::GetValue(localVars(iPoint,iVar));
      counter++;
    }
  }
  int nRecurseMax = 0;
  SU2_MPI::Reduce(&nRecurse, &nRecurseMax, 1, MPI_INT, MPI_MAX, MASTER_NODE, SU2_MPI::GetComm());

  if (rank == MASTER_NODE) {
    cout << "Number of recursions: " << nRecurseMax << ".\n"
            "Elapsed time: " << SU2_MPI::Wtime()-t0 << "s.\n" << endl;
  }
}

void CSolver::ReadSU2RestartMetadata(CGeometry *geometry, CConfig *config, bool adjoint, const string& filename) const {
  SU2_ZONE_SCOPED

  su2double aoA = config->GetAoA();
  su2double aoS = config->GetAoS();
  su2double bcThrust = config->GetInitialBCThrust();
  su2double dCDDCL = config->GetdCDDCL();
  su2double dCMxDCL = config->GetdCMxDCL();
  su2double dCMyDCL = config->GetdCMyDCL();
  su2double dCMzDCL = config->GetdCMzDCL();
  su2double spPressureDrop = config->GetStreamwisePeriodicPressureDrop();
  string::size_type position;
  unsigned long innerIter = 0;
  ifstream restartFile;

  /*--- Carry on with ASCII metadata reading. ---*/

  restartFile.open(filename.data(), ios::in);
  if (restartFile.fail()) {
    if (rank == MASTER_NODE) {
      cout << " Warning: There is no restart file (" << filename.data() << ")."<< endl;
      cout << " Computation will continue without updating metadata parameters." << endl;
    }
  }
  else {

    string textLine;

    /*--- Space for extra info (if any) ---*/

    while (getline (restartFile, textLine)) {

      /*--- External iteration ---*/

      position = textLine.find ("ITER=",0);
      if (position != string::npos) {
       // TODO: 'ITER=' has 5 chars, not 9!
        textLine.erase (0,9); innerIter = atoi(textLine.c_str());
      }

      /*--- Angle of attack ---*/

      position = textLine.find ("AOA=",0);
      if (position != string::npos) {
        textLine.erase (0,4); aoA = atof(textLine.c_str());
      }

      /*--- Sideslip angle ---*/

      position = textLine.find ("SIDESLIP_ANGLE=",0);
      if (position != string::npos) {
        textLine.erase (0,15); aoS = atof(textLine.c_str());
      }

      /*--- BCThrust angle ---*/

      position = textLine.find ("INITIAL_BCTHRUST=",0);
      if (position != string::npos) {
        textLine.erase (0,17); bcThrust = atof(textLine.c_str());
      }

      /*--- dCD_dCL coefficient ---*/

      position = textLine.find ("DCD_DCL_VALUE=",0);
      if (position != string::npos) {
        textLine.erase (0,14); dCDDCL = atof(textLine.c_str());
      }

      /*--- dCMx_dCL coefficient ---*/

      position = textLine.find ("DCMX_DCL_VALUE=",0);
      if (position != string::npos) {
        textLine.erase (0,15); dCMxDCL = atof(textLine.c_str());
      }

      /*--- dCMy_dCL coefficient ---*/

      position = textLine.find ("DCMY_DCL_VALUE=",0);
      if (position != string::npos) {
        textLine.erase (0,15); dCMyDCL = atof(textLine.c_str());
      }

      /*--- dCMz_dCL coefficient ---*/

      position = textLine.find ("DCMZ_DCL_VALUE=",0);
      if (position != string::npos) {
        textLine.erase (0,15); dCMzDCL = atof(textLine.c_str());
      }

      /*--- Streamwise periodic pressure drop for prescribed massflow cases. ---*/

      position = textLine.find ("STREAMWISE_PERIODIC_PRESSURE_DROP=",0);
      if (position != string::npos) {
        // Erase the name from the line, 'STREAMWISE_PERIODIC_PRESSURE_DROP=' has 34 chars.
        textLine.erase (0,34); spPressureDrop = atof(textLine.c_str());
      }

    }

    /*--- Close the restart meta file. ---*/

    restartFile.close();

  }


  /*--- Load the metadata. ---*/

  /*--- Angle of attack ---*/

  if (!config->GetDiscardInFiles()) {
    if ((config->GetAoA() != aoA) && (rank == MASTER_NODE)) {
      cout.precision(6);
      cout <<"WARNING: AoA in the solution file (" << aoA << " deg.) +" << endl;
      cout << "         AoA offset in mesh file (" << config->GetAoAOffset() << " deg.) = " << aoA + config->GetAoAOffset() << " deg." << endl;
    }
    config->SetAoA(aoA + config->GetAoAOffset());
  }

  else {
    if ((config->GetAoA() != aoA) && (rank == MASTER_NODE))
      cout <<"WARNING: Discarding the AoA in the solution file." << endl;
  }

  /*--- Sideslip angle ---*/

  if (!config->GetDiscardInFiles()) {
    if ((config->GetAoS() != aoS) && (rank == MASTER_NODE)) {
      cout.precision(6);
      cout <<"WARNING: AoS in the solution file (" << aoS << " deg.) +" << endl;
      cout << "         AoS offset in mesh file (" << config->GetAoSOffset() << " deg.) = " << aoS + config->GetAoSOffset() << " deg." << endl;
    }
    config->SetAoS(aoS + config->GetAoSOffset());
  }
  else {
    if ((config->GetAoS() != aoS) && (rank == MASTER_NODE))
      cout <<"WARNING: Discarding the AoS in the solution file." << endl;
  }

  /*--- BCThrust ---*/

  if (!config->GetDiscardInFiles()) {
    if ((config->GetInitialBCThrust() != bcThrust) && (rank == MASTER_NODE))
      cout <<"WARNING: SU2 will use the initial BC Thrust provided in the solution file: " << bcThrust << " lbs." << endl;
    config->SetInitialBCThrust(bcThrust);
  }
  else {
    if ((config->GetInitialBCThrust() != bcThrust) && (rank == MASTER_NODE))
      cout <<"WARNING: Discarding the BC Thrust in the solution file." << endl;
  }


  if (!config->GetDiscardInFiles()) {

    if ((config->GetdCDDCL() != dCDDCL) && (rank == MASTER_NODE))
      cout <<"WARNING: SU2 will use the dCD/dCL provided in the direct solution file: " << dCDDCL << "." << endl;
    config->SetdCDDCL(dCDDCL);

    if ((config->GetdCMxDCL() != dCMxDCL) && (rank == MASTER_NODE))
      cout <<"WARNING: SU2 will use the dCMx/dCL provided in the direct solution file: " << dCMxDCL << "." << endl;
    config->SetdCMxDCL(dCMxDCL);

    if ((config->GetdCMyDCL() != dCMyDCL) && (rank == MASTER_NODE))
      cout <<"WARNING: SU2 will use the dCMy/dCL provided in the direct solution file: " << dCMyDCL << "." << endl;
    config->SetdCMyDCL(dCMyDCL);

    if ((config->GetdCMzDCL() != dCMzDCL) && (rank == MASTER_NODE))
      cout <<"WARNING: SU2 will use the dCMz/dCL provided in the direct solution file: " << dCMzDCL << "." << endl;
    config->SetdCMzDCL(dCMzDCL);

  }

  else {

    if ((config->GetdCDDCL() != dCDDCL) && (rank == MASTER_NODE))
      cout <<"WARNING: Discarding the dCD/dCL in the direct solution file." << endl;

    if ((config->GetdCMxDCL() != dCMxDCL) && (rank == MASTER_NODE))
      cout <<"WARNING: Discarding the dCMx/dCL in the direct solution file." << endl;

    if ((config->GetdCMyDCL() != dCMyDCL) && (rank == MASTER_NODE))
      cout <<"WARNING: Discarding the dCMy/dCL in the direct solution file." << endl;

    if ((config->GetdCMzDCL() != dCMzDCL) && (rank == MASTER_NODE))
      cout <<"WARNING: Discarding the dCMz/dCL in the direct solution file." << endl;

  }

  if (!config->GetDiscardInFiles()) {
    if ((config->GetStreamwisePeriodicPressureDrop() != spPressureDrop) && (rank == MASTER_NODE))
      cout <<"WARNING: SU2 will use the STREAMWISE_PERIODIC_PRESSURE_DROP provided in the direct solution file: " << std::setprecision(16) << spPressureDrop << endl;
    config->SetStreamwisePeriodicPressureDrop(spPressureDrop);
  }
  else {
    if ((config->GetStreamwisePeriodicPressureDrop() != spPressureDrop) && (rank == MASTER_NODE))
      cout <<"WARNING: Discarding the STREAMWISE_PERIODIC_PRESSURE_DROP in the direct solution file." << endl;
  }

  /*--- External iteration ---*/

  if ((!config->GetDiscardInFiles()) && (!adjoint || (adjoint && config->GetRestart())))
    config->SetExtIterOffSet(innerIter);

}

void CSolver::LoadInletProfile(CGeometry **geometry,
                               CSolver ***solver,
                               CConfig *config,
                               int iter,
                               unsigned short valKindSolver,
                               unsigned short valKindMarker) const {
  SU2_ZONE_SCOPED

  /*-- First, set the solver and marker kind for the particular problem at
   hand. Note that, in the future, these routines can be used for any solver
   and potentially any marker type (beyond inlets). ---*/

  const auto kindSolver = valKindSolver;
  const auto kindMarker = valKindMarker;


  auto profileFilename = config->GetInletFileName();

  const auto turbulence = config->GetKindTurbModel() != TurbModel::NONE;
  const unsigned short nVarTurb = turbulence ? solver[MESH_0][TURB_SOL]->GetnVar() : 0;

  const auto species = config->GetKindSpeciesModel() != SpeciesModel::NONE;
  const unsigned short nVarSpecies = species ? solver[MESH_0][SPECIES_SOL]->GetnVar() : 0;

  /*--- names of the columns in the profile ---*/
  vector<string> columnNames;
  vector<string> columnValues;

  /*--- Count the number of columns that we have for this flow case,
   excluding the coordinates. Here, we have 2 entries for the total
   conditions or mass flow, another nDim for the direction vector, and
   finally entries for the number of turbulence variables. This is only
   necessary in case we are writing a template profile file or for Inlet
   Interpolation purposes. ---*/

  const unsigned short nColInletFile = 2 + nDim + nVarTurb + nVarSpecies;

  /*--- for incompressible flow, we can switch the energy equation off ---*/
  /*--- for now, we write the temperature even if we are not using it ---*/
  /*--- because a number of routines depend on the presence of the temperature field ---*/
  //if (config->GetEnergy_Equation() ==false)
  //nColInletFile = nColInletFile -1;

  // create vector of column names
  for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {

    /*--- Skip if this is the wrong type of marker. ---*/
    if (config->GetMarkerAllKindBC(iMarker) != kindMarker) continue;

    const string markerTag = config->GetMarkerAllTagBound(iMarker);

    std::stringstream columnName,columnValue;
    columnValue << setprecision(15);
    columnValue << std::scientific;

    // Set the variables to store the flow variables. For a subsonic inlet the total conditions
    // are stored in pValue and tValue and the flow direction in flowDirOrVel, while for a
    // supersonic inlet the static conditions are stored in pValue and tValue and the flow
    // velocity in flowDirOrVel.
    su2double pValue{}, tValue{};
    const su2double* flowDirOrVel = nullptr;

    if (kindMarker == INLET_FLOW) {
      pValue = config->GetInletPtotal(markerTag);
      tValue = config->GetInletTtotal(markerTag);
      flowDirOrVel = config->GetInletFlowDir(markerTag);
    } else if (kindMarker == SUPERSONIC_INLET) {
      pValue = config->GetInletPressure(markerTag);
      tValue = config->GetInletTemperature(markerTag);
      flowDirOrVel = config->GetInletVelocity(markerTag);
    } else {
      SU2_MPI::Error("Unsupported type of inlet.", CURRENT_FUNCTION);
    }
    columnValue << tValue << "\t" << pValue << "\t";
    for (unsigned short iDim = 0; iDim < nDim; iDim++) {
      columnValue << flowDirOrVel[iDim] << "\t";
    }

    columnName << left << setw(24) << "# COORD-X" << left << setw(24) << "COORD-Y";
    if (nDim == 3) columnName << left << setw(24) << "COORD-Z";

    if (kindMarker == SUPERSONIC_INLET) {
      columnName << left << setw(24) << "TEMPERATURE" << left << setw(24) << "PRESSURE";
    } else if (config->GetKindRegime() == EnumRegime::COMPRESSIBLE) {
      switch (config->GetKindInlet()) {
        /*--- compressible conditions ---*/
        case InletType::TOTAL_CONDITIONS:
          columnName << left << setw(24) << "TOTAL_TEMPERATURE" << left << setw(24) << "TOTAL_PRESSURE";
          break;
        case InletType::MASS_FLOW:
          columnName << left << setw(24) << "DENSITY" << left << setw(24) << "VELOCITY";
          break;
        default:
          SU2_MPI::Error("Unsupported INLET_TYPE.", CURRENT_FUNCTION);
          break;
      }
    } else {
      switch (config->GetKindIncInlet(markerTag)) {
        /*--- incompressible conditions ---*/
        case InletType::VELOCITY_INLET:
          columnName << left << setw(24) << "TEMPERATURE " << left << setw(24) << "VELOCITY";
          break;
        case InletType::PRESSURE_INLET:
          columnName << left << setw(24) << "TEMPERATURE" << left << setw(24) << "PRESSURE";
          break;
        default:
          SU2_MPI::Error("Unsupported INC_INLET_TYPE.", CURRENT_FUNCTION);
          break;
      }
    }

    if (kindMarker == SUPERSONIC_INLET) {
      columnName << left << setw(24) << "VELOCITY-X" << left << setw(24) << "VELOCITY-Y";
      if (nDim == 3) columnName << left << setw(24) << "VELOCITY-Z";
    } else {
      columnName << left << setw(24) << "NORMAL-X" << left << setw(24) << "NORMAL-Y";
      if (nDim == 3) columnName << left << setw(24) << "NORMAL-Z";
    }

    switch (TurbModelFamily(config->GetKindTurbModel())) {
      case TurbFamily::NONE:
        break;
      case TurbFamily::SA:
        /*--- 1-equation turbulence model: SA ---*/
        columnName << left << setw(24) << "NU_TILDE";
        columnValue << config->GetNuFactorFreeStream() * config->GetViscosityFreeStream() / config->GetDensityFreeStream() <<"\t";
        break;
      case TurbFamily::KW:
        /*--- 2-equation turbulence model (SST) ---*/
        columnName << left << setw(24) << "TKE" << left << setw(24) << "DISSIPATION";
        columnValue << config->GetTkeFreeStream() << "\t" << config->GetOmegaFreeStream() <<"\t";
        break;
    }

    switch (config->GetKindSpeciesModel()) {
      case SpeciesModel::NONE: break;
      case SpeciesModel::SPECIES_TRANSPORT:
        for (unsigned short iVar = 0; iVar < nVarSpecies; iVar++) {
          columnName << left << setw(24) << "SPECIES_" + std::to_string(iVar);
          columnValue << config->GetInletSpeciesVal(markerTag)[iVar] << "\t";
        }
        break;
      case SpeciesModel::FLAMELET: {
        const auto& flameletConfigOptions = config->GetFlameletParsedOptions();
        /*--- 2-equation flamelet model ---*/
        columnName << left << setw(24) << "PROGRESSVAR" << left << setw(24) << "ENTHALPYTOT";
        columnValue << config->GetInletSpeciesVal(markerTag)[0] << "\t" << config->GetInletSpeciesVal(markerTag)[1] <<"\t";
        /*--- auxiliary species transport equations ---*/
        for (unsigned short iReactant = 0; iReactant < flameletConfigOptions.nUserScalars; iReactant++) {
          columnName << left << setw(24) << flameletConfigOptions.userScalarNames[iReactant];
          columnValue << config->GetInletSpeciesVal(markerTag)[flameletConfigOptions.nControlVars + iReactant] << "\t";
        }
        break;
      }
    }

    columnNames.push_back(columnName.str());
    columnValues.push_back(columnValue.str());

  }

  /*--- There are no markers of this type. ---*/

  const unsigned short hasNames = !columnNames.empty();
  unsigned short anyHasNames;
  SU2_MPI::Allreduce(&hasNames, &anyHasNames, 1, MPI_UNSIGNED_SHORT, MPI_MAX, SU2_MPI::GetComm());
  if (!anyHasNames) return;

  /*--- Read the profile data from an ASCII file. ---*/

  CMarkerProfileReaderFVM profileReader(geometry[MESH_0], config, profileFilename, kindMarker, nColInletFile, columnNames, columnValues);

  /*--- Load data from the restart into correct containers. ---*/

  unsigned long markerCounter = 0;
  unsigned short localFailure = 0;

  const su2double tolerance = config->GetInletProfileMatchingTolerance();

  for (auto iMarker = 0ul; iMarker < config->GetnMarkerAll(); iMarker++) {

    /*--- Skip if this is the wrong type of marker. ---*/

    if (config->GetMarkerAllKindBC(iMarker) != kindMarker) continue;

    /*--- Get tag in order to identify the correct inlet data. ---*/

    const auto markerTag = config->GetMarkerAllTagBound(iMarker);

    for (auto jMarker = 0ul; jMarker < profileReader.GetNumberOfProfiles(); jMarker++) {

      /*--- If we have not found the matching marker string, continue to next marker. ---*/

      if (profileReader.GetTagForProfile(jMarker) != markerTag) continue;

      /*--- Increment our counter for marker matches. ---*/

      markerCounter++;

      /*--- Get data for this profile. ---*/

      const vector<passivedouble>& inletData = profileReader.GetDataForProfile(jMarker);
      const auto nColumns = profileReader.GetNumberOfColumnsInProfile(jMarker);
      vector<su2double> inletDataInterpolated ((nColInletFile+nDim)*geometry[MESH_0]->nVertex[iMarker]);

      /*--- Define Inlet Values vectors before and after interpolation (if needed) ---*/
      vector<su2double> inletValues(nColInletFile+nDim);
      vector<su2double> inletInterpolated(nColumns);

      const auto nRows = profileReader.GetNumberOfRowsInProfile(jMarker);

      /*--- Pointer to call Set and Evaluate functions. ---*/
      vector<C1DInterpolation*> interpolator(nColumns,nullptr);
      string interpolationFunction, interpolationType;

      /*--- Define the reference for interpolation. ---*/
      unsigned short radiusIndex=0;
      vector<su2double> inletRadii = profileReader.GetColumnForProfile(jMarker, radiusIndex);
      vector<su2double> interpolationColumn (nRows);

      bool interpolate = true;

      switch(config->GetKindInletInterpolationFunction()){

        case (InletSpanwiseInterp::NONE):
          interpolate = false;
          break;

        case (InletSpanwiseInterp::AKIMA_1D):
          for (auto iCol=0ul; iCol < nColumns; iCol++){
            interpolationColumn = profileReader.GetColumnForProfile(jMarker, iCol);
            interpolator[iCol] = new CAkimaInterpolation(inletRadii,interpolationColumn);
          }
          interpolationFunction = "AKIMA";
          break;

        case (InletSpanwiseInterp::LINEAR_1D):
          for (auto iCol=0ul; iCol < nColumns; iCol++){
            interpolationColumn = profileReader.GetColumnForProfile(jMarker, iCol);
            interpolator[iCol] = new CLinearInterpolation(inletRadii,interpolationColumn);
          }
          interpolationFunction = "LINEAR";
          break;

        case (InletSpanwiseInterp::CUBIC_1D):
          for (auto iCol=0ul; iCol < nColumns; iCol++){
            interpolationColumn = profileReader.GetColumnForProfile(jMarker, iCol);
            interpolator[iCol] = new CCubicSpline(inletRadii,interpolationColumn);
          }
          interpolationFunction = "CUBIC";
          break;

        default:
          SU2_MPI::Error("Unknown type of interpolation function for inlets.\n",CURRENT_FUNCTION);
          break;
      }

      if (interpolate){
        switch(config->GetKindInletInterpolationType()){
          case(InletInterpType::VR_VTHETA):
            interpolationType="VR_VTHETA";
            break;
          case(InletInterpType::ALPHA_PHI):
            interpolationType="ALPHA_PHI";
            break;
        }
        cout<<"Inlet Interpolation being done using "<<interpolationFunction
            <<" function and type "<<interpolationType<<" for "<< markerTag<<endl;
        if(nDim == 3)
          cout<<"Ensure the flow direction is in z direction"<<endl;
        else if (nDim == 2)
          cout<<"Ensure the flow direction is in x direction"<<endl;
      }
      else {
        cout<<"No Inlet Interpolation being used"<<endl;
      }

      /*--- Loop through the nodes on this marker. ---*/

      for (auto iVertex = 0ul; iVertex < geometry[MESH_0]->nVertex[iMarker]; iVertex++) {

        const auto iPoint = geometry[MESH_0]->vertex[iMarker][iVertex]->GetNode();
        const auto coord = geometry[MESH_0]->nodes->GetCoord(iPoint);

        if (!interpolate) {

          su2double minDist = 1e16;

          /*--- Find the distance to the closest point in our inlet profile data. ---*/

          for (auto iRow = 0ul; iRow < nRows; iRow++) {

            /*--- Get the coords for this data point. ---*/

            const auto index = iRow*nColumns;

            const auto dist = GeometryToolbox::Distance(nDim, coord, &inletData[index]);

            /*--- Check is this is the closest point and store data if so. ---*/

            if (dist < minDist) {
              minDist = dist;
              for (auto iVar = 0ul; iVar < nColumns; iVar++)
                inletValues[iVar] = inletData[index+iVar];
            }

          }

          /*--- If the diff is less than the tolerance, match the two.
          We could modify this to simply use the nearest neighbor, or
          eventually add something more elaborate here for interpolation. ---*/

          if (minDist < tolerance) {

            solver[MESH_0][kindSolver]->SetInletAtVertex(inletValues.data(), iMarker, iVertex);

          } else {

            unsigned long globalIndex = geometry[MESH_0]->nodes->GetGlobalIndex(iPoint);
            cout << "WARNING: Did not find a match between the points in the inlet file\n";
            cout << "and point " << globalIndex;
            cout << std::scientific;
            cout << " at location: [" << coord[0] << ", " << coord[1];
            if (nDim==3) cout << ", " << coord[2];
            cout << "]\n";
            cout << "Distance to closest point: " << minDist << "\n";
            cout << "Current tolerance:         " << tolerance << "\n\n";
            cout << "You can increase the tolerance for point matching by changing the value\n";
            cout << "of the option INLET_MATCHING_TOLERANCE in your *.cfg file." << endl;
            localFailure++;
            break;
          }

        }
        else { // interpolate

          /* --- Calculating the radius and angle of the vertex ---*/
          /* --- Flow should be in z direction for 3D cases ---*/
          /* --- Or in x direction for 2D cases ---*/
          const su2double interpRadius = sqrt(pow(coord[0],2)+ pow(coord[1],2));
          const su2double theta = atan2(coord[1],coord[0]);

          /* --- Evaluating and saving the final spline data ---*/
          for (auto iVar=0ul; iVar < nColumns; iVar++){

            /*---Evaluate spline will get the respective value of the Data set (column) specified
            for that interpolator[iVar], cycling through all columns to get all the
            data for that vertex ---*/
            inletInterpolated[iVar]=interpolator[iVar]->EvaluateSpline(interpRadius);
            if (interpRadius < inletRadii.front() || interpRadius > inletRadii.back()) {
              cout << "WARNING: Did not find a match between the radius in the inlet file " ;
              cout << std::scientific;
              cout << "at location: [" << coord[0] << ", " << coord[1];
              if (nDim == 3) {cout << ", " << coord[2];}
              cout << "]";
              cout << " with Radius: "<< interpRadius << endl;
              cout << "You can add a row for Radius: " << interpRadius <<" in the inlet file ";
              cout << "to eliminate this issue or give proper data" << endl;
              localFailure++;
              break;
            }
          }

          /*--- Correcting for Interpolation Type ---*/

          inletValues = CorrectedInletValues(inletInterpolated, theta, nDim, coord,
                                              nVarTurb, config->GetKindInletInterpolationType());

          solver[MESH_0][kindSolver]->SetInletAtVertex(inletValues.data(), iMarker, iVertex);

          for (unsigned short iVar=0; iVar < (nColInletFile+nDim); iVar++)
            inletDataInterpolated[iVertex*(nColInletFile+nDim)+iVar] = inletValues[iVar];

        }

      } // end iVertex loop

      if (config->GetPrintInletInterpolatedData()) {
        PrintInletInterpolatedData(inletDataInterpolated, profileReader.GetTagForProfile(jMarker),
                                   geometry[MESH_0]->nVertex[iMarker], nDim, nColInletFile+nDim);
      }

      for (auto& interp : interpolator) delete interp;

    } // end jMarker loop

    if (localFailure > 0) break;

  } // end iMarker loop

  unsigned short globalFailure;
  SU2_MPI::Allreduce(&localFailure, &globalFailure, 1, MPI_UNSIGNED_SHORT, MPI_SUM, SU2_MPI::GetComm());

  if (globalFailure > 0) {
    SU2_MPI::Error("Prescribed inlet data does not match markers within tolerance.", CURRENT_FUNCTION);
  }

  /*--- Copy the inlet data down to the coarse levels if multigrid is active.
   Here, we use a face area-averaging to restrict the values. ---*/

  for (auto iMesh = 1u; iMesh <= config->GetnMGLevels(); iMesh++) {
    for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
      if (config->GetMarkerAllKindBC(iMarker) == kindMarker) {

        const auto markerTag = config->GetMarkerAllTagBound(iMarker);

        /*--- Check the number of columns and allocate temp array. ---*/

        unsigned short nColumns = 0;
        for (auto jMarker = 0ul; jMarker < profileReader.GetNumberOfProfiles(); jMarker++) {
          if (profileReader.GetTagForProfile(jMarker) == markerTag) {
            nColumns = profileReader.GetNumberOfColumnsInProfile(jMarker);
            break;
          }
        }
        vector<su2double> inletValues(nColumns);
        vector<su2double> inletFine(nColumns);

        /*--- Loop through the nodes on this marker. ---*/

        for (auto iVertex = 0ul; iVertex < geometry[iMesh]->nVertex[iMarker]; iVertex++) {

          /*--- Get the coarse mesh point and compute the boundary area. ---*/

          const auto iPoint = geometry[iMesh]->vertex[iMarker][iVertex]->GetNode();
          const auto normal = geometry[iMesh]->vertex[iMarker][iVertex]->GetNormal();
          const su2double areaParent = GeometryToolbox::Norm(nDim, normal);

          /*--- Reset the values for the coarse point. ---*/

          for (auto& v : inletValues) v = 0.0;

          /*-- Loop through the children and extract the inlet values
           from those nodes that lie on the boundary as well as their
           boundary area. We build a face area-averaged value for the
           coarse point values from the fine grid points. Note that
           children from the interior volume will not be included in
           the averaging. ---*/

          for (auto iChildren = 0u; iChildren < geometry[iMesh]->nodes->GetnChildrenCV(iPoint); iChildren++) {
            const auto areaChildren =
                solver[iMesh-1][kindSolver]->GetInletAtVertex(iMarker, iVertex, geometry[iMesh-1], inletFine.data());
            for (auto iVar = 0u; iVar < nColumns; iVar++)
              inletValues[iVar] += inletFine[iVar] * areaChildren / areaParent;
          }

          /*--- Set the boundary area-averaged inlet values for the coarse point. ---*/

          solver[iMesh][kindSolver]->SetInletAtVertex(inletValues.data(), iMarker, iVertex);

        }
      }
    }
  }

}


void CSolver::ComputeVertexTractions(CGeometry *geometry, const CConfig *config){
  SU2_ZONE_SCOPED

  const bool viscousFlow = config->GetViscous();
  const su2double pressureInf = config->GetPressureFreeStreamND();

  for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {

    /*--- If this is defined as a wall ---*/
    if (!config->GetSolidWall(iMarker)) continue;

    // Loop over the vertices
    for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; iVertex++) {

      // Recover the point index
      const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

      su2double auxForce[3] = {0.0};

      // Check if the node belongs to the domain (i.e, not a halo node).
      if (geometry->nodes->GetDomain(iPoint)) {

        // Get the normal at the vertex: this normal goes inside the fluid domain.
        const su2double* normal = geometry->vertex[iMarker][iVertex]->GetNormal();

        // Retrieve the values of pressure
        const su2double pn = baseNodes->GetPressure(iPoint);

        // Calculate tn in the fluid nodes for the inviscid term --> Units of force (non-dimensional).
        for (unsigned short iDim = 0; iDim < nDim; iDim++)
          auxForce[iDim] = -(pn-pressureInf)*normal[iDim];

        // Calculate tn in the fluid nodes for the viscous term
        if (viscousFlow) {
          const su2double viscosity = baseNodes->GetLaminarViscosity(iPoint);
          su2double tau[3][3] = {{}};
          CNumerics::ComputeStressTensor(nDim, tau, baseNodes->GetVelocityGradient(iPoint), viscosity);
          for (unsigned short iDim = 0; iDim < nDim; iDim++) {
            auxForce[iDim] += GeometryToolbox::DotProduct(nDim, tau[iDim], normal);
          }
        }
      }

      // Redimensionalize the forces (Lref is 1, thus only Pref is needed).
      for (unsigned short iDim = 0; iDim < nDim; iDim++) {
        vertexTraction[iMarker][iVertex][iDim] = config->GetPressureRef() * auxForce[iDim];
      }
    }
  }

}

void CSolver::RegisterVertexTractions(CGeometry *geometry, const CConfig *config){
  SU2_ZONE_SCOPED

  unsigned short iMarker, iDim;
  unsigned long iVertex, iPoint;

  /*--- Loop over all the markers ---*/
  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {

    /*--- If this is defined as a wall ---*/
    if (!config->GetSolidWall(iMarker)) continue;

    /*--- Loop over the vertices ---*/
    SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
    for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {

      /*--- Recover the point index ---*/
      iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

      /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/
      if (!geometry->nodes->GetDomain(iPoint)) continue;

      /*--- Register the vertex traction as output ---*/
      for (iDim = 0; iDim < nDim; iDim++) {
        AD::RegisterOutput(vertexTraction[iMarker][iVertex][iDim]);
      }
    }
    END_SU2_OMP_FOR
  }

}

void CSolver::SetVertexTractionsAdjoint(CGeometry *geometry, const CConfig *config){
  SU2_ZONE_SCOPED

  unsigned short iMarker, iDim;
  unsigned long iVertex, iPoint;
  AD::Identifier index;

  /*--- Loop over all the markers ---*/
  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {

    /*--- If this is defined as a wall ---*/
    if (!config->GetSolidWall(iMarker)) continue;

    /*--- Loop over the vertices ---*/
    SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
    for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {

      /*--- Recover the point index ---*/
      iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

      /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/
      if (!geometry->nodes->GetDomain(iPoint)) continue;

      /*--- Set the adjoint of the vertex traction from the value received ---*/
      for (iDim = 0; iDim < nDim; iDim++) {
        AD::SetIndex(index, vertexTraction[iMarker][iVertex][iDim]);
        AD::SetDerivative(index, SU2_TYPE::GetValue(vertexTractionAdjoint[iMarker][iVertex][iDim]));
      }
    }
    END_SU2_OMP_FOR
  }

}


void CSolver::SetVerificationSolution(unsigned short nDim,
                                      unsigned short nVar,
                                      CConfig        *config) {
  SU2_ZONE_SCOPED

  /*--- Determine the verification solution to be set and
        allocate memory for the corresponding class. ---*/
  switch( config->GetVerificationSolution() ) {

    case VerificationSolution::NONE:
      verificationSolution = nullptr; break;
    case VerificationSolution::INVISCID_VORTEX:
      verificationSolution = new CInviscidVortexSolution(nDim, nVar, mgLevel, config); break;
    case VerificationSolution::RINGLEB:
      verificationSolution = new CRinglebSolution(nDim, nVar, mgLevel, config); break;
    case VerificationSolution::NS_UNIT_QUAD:
      verificationSolution = new CNSUnitQuadSolution(nDim, nVar, mgLevel, config); break;
    case VerificationSolution::TAYLOR_GREEN_VORTEX:
      verificationSolution = new CTGVSolution(nDim, nVar, mgLevel, config); break;
    case VerificationSolution::INC_TAYLOR_GREEN_VORTEX:
      verificationSolution = new CIncTGVSolution(nDim, nVar, mgLevel, config); break;
    case VerificationSolution::MMS_NS_UNIT_QUAD:
      verificationSolution = new CMMSNSUnitQuadSolution(nDim, nVar, mgLevel, config); break;
    case VerificationSolution::MMS_NS_UNIT_QUAD_WALL_BC:
      verificationSolution = new CMMSNSUnitQuadSolutionWallBC(nDim, nVar, mgLevel, config); break;
    case VerificationSolution::MMS_NS_TWO_HALF_CIRCLES:
      verificationSolution = new CMMSNSTwoHalfCirclesSolution(nDim, nVar, mgLevel, config); break;
    case VerificationSolution::MMS_NS_TWO_HALF_SPHERES:
      verificationSolution = new CMMSNSTwoHalfSpheresSolution(nDim, nVar, mgLevel, config); break;
    case VerificationSolution::MMS_INC_EULER:
      verificationSolution = new CMMSIncEulerSolution(nDim, nVar, mgLevel, config); break;
    case VerificationSolution::MMS_INC_NS:
      verificationSolution = new CMMSIncNSSolution(nDim, nVar, mgLevel, config); break;
    case VerificationSolution::USER_DEFINED_SOLUTION:
      verificationSolution = new CUserDefinedSolution(nDim, nVar, mgLevel, config); break;
  }
}

void CSolver::ComputeResidualMultizone(const CGeometry *geometry, const CConfig *config){
  SU2_ZONE_SCOPED

  SU2_OMP_PARALLEL {

  /*--- Set Residuals to zero ---*/
  SU2_OMP_MASTER
  for (unsigned short iVar = 0; iVar < nVar; iVar++){
    residualBGS[iVar] = 0.0;
    residualMaxBGS[iVar] = 0.0;
  }
  END_SU2_OMP_MASTER

  vector<su2double> resMax(nVar,0.0), resRMS(nVar,0.0);
  vector<const su2double*> coordMax(nVar,nullptr);
  vector<unsigned long> idxMax(nVar,0);

  /*--- Set the residuals and BGSSolution_k to solution for next multizone outer iteration. ---*/
  SU2_OMP_FOR_STAT(roundUpDiv(nPoint,2*omp_get_num_threads()))
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
    const su2double domain = (iPoint < nPointDomain);
    for (unsigned short iVar = 0; iVar < nVar; iVar++) {
      const su2double res = (baseNodes->GetBGSSolution(iPoint,iVar) - baseNodes->GetBGSSolutionK(iPoint,iVar))*domain;

      /*--- Update residual information for current thread. ---*/
      resRMS[iVar] += res*res;
      if (fabs(res) > resMax[iVar]) {
        resMax[iVar] = fabs(res);
        idxMax[iVar] = iPoint;
        coordMax[iVar] = geometry->nodes->GetCoord(iPoint);
      }
    }
  }
  END_SU2_OMP_FOR

  /*--- Reduce residual information over all threads in this rank. ---*/
  SU2_OMP_CRITICAL
  for (unsigned short iVar = 0; iVar < nVar; iVar++) {
    residualBGS[iVar] += resRMS[iVar];
    AddResMaxBGS(iVar, resMax[iVar], geometry->nodes->GetGlobalIndex(idxMax[iVar]), coordMax[iVar]);
  }
  END_SU2_OMP_CRITICAL
  SU2_OMP_BARRIER

  SetResidualBGS(geometry, config);

  }
  END_SU2_OMP_PARALLEL
}

void CSolver::BasicLoadRestart(CGeometry *geometry, const CConfig *config, const string& filename, unsigned long skipVars) {
  SU2_ZONE_SCOPED

  /*--- Read and store the restart metadata. ---*/

//  Read_SU2_Restart_Metadata(geometry[MESH_0], config, true, filename);

  /*--- Load data from the restart into correct containers. ---*/

  unsigned long iPointGlobalLocal = 0;

  for (auto iPointGlobal = 0ul; iPointGlobal < geometry->GetGlobalNPointDomain(); iPointGlobal++ ) {

    /*--- Retrieve local index. If this node from the restart file lives
     on the current processor, we will load and instantiate the vars. ---*/

    const auto iPointLocal = geometry->GetGlobalToLocalPoint(iPointGlobal);

    if (iPointLocal > -1) {

      /*--- We need to store this point's data, so jump to the correct
       offset in the buffer of data from the restart file and load it. ---*/

      const auto index = iPointGlobalLocal*restartVars[1] + skipVars;

      for (auto iVar = 0u; iVar < nVar; iVar++) {
        baseNodes->SetSolution(iPointLocal, iVar, restartData[index+iVar]);
      }

      iPointGlobalLocal++;
    }

  }

  /*--- Delete the class memory that is used to load the restart. ---*/

  restartVars = decltype(restartVars){};
  restartData = decltype(restartData){};

  /*--- Detect a wrong solution file ---*/

  if (iPointGlobalLocal != nPointDomain) {
    SU2_MPI::Error(string("The solution file ") + filename + string(" doesn't match with the mesh file!\n") +
                   string("It could be empty lines at the end of the file."), CURRENT_FUNCTION);
  }
}

void CSolver::SavelibROM(CGeometry *geometry, CConfig *config, bool converged) {
  SU2_ZONE_SCOPED

#if defined(HAVE_LIBROM) && !defined(CODI_FORWARD_TYPE) && !defined(CODI_REVERSE_TYPE)
  const bool unsteady            = config->GetTime_Domain();
  const string filename          = config->GetlibROMbase_FileName();
  const unsigned long TimeIter   = config->GetTimeIter();
  const unsigned long nTimeIter  = config->GetnTime_Iter();
  const int maxBasisDim          = config->GetMax_BasisDim();
  const int save_freq            = config->GetRom_SaveFreq();
  int dim = int(nPointDomain * nVar);
  bool incremental = false;

  if (!u_basis_generator) {

    /*--- Define SVD basis generator ---*/
    auto timesteps = static_cast<int>(nTimeIter - TimeIter);
    CAROM::Options svd_options = CAROM::Options(dim, timesteps, -1,
                                                false, true).setMaxBasisDimension(int(maxBasisDim));

    if (config->GetKind_PODBasis() == POD_KIND::STATIC) {
      if (rank == MASTER_NODE) std::cout << "Creating static basis generator." << std::endl;

      if (unsteady) {
        if (rank == MASTER_NODE) std::cout << "Incremental basis generator recommended for unsteady simulations." << std::endl;
      }
    }
    else {
      if (rank == MASTER_NODE) std::cout << "Creating incremental basis generator." << std::endl;

      svd_options.setIncrementalSVD(1.0e-3, config->GetDelta_UnstTime(),
                                    1.0e-2, config->GetDelta_UnstTime()*nTimeIter, true).setDebugMode(false);
      incremental = true;
    }

    u_basis_generator.reset(new CAROM::BasisGenerator(
      svd_options, incremental,
      filename));

    // Save mesh ordering
    std::ofstream f;
    f.open(filename + "_mesh_" + to_string(rank) + ".csv");
      for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
        unsigned long globalPoint = geometry->nodes->GetGlobalIndex(iPoint);
        auto Coord = geometry->nodes->GetCoord(iPoint);

        for (unsigned long iDim; iDim < nDim; iDim++) {
          f << Coord[iDim] << ", ";
        }
        f << globalPoint << "\n";
      }
    f.close();
  }

  if (unsteady && (TimeIter % save_freq == 0)) {
    // give solution and time steps to libROM:
    su2double dt = config->GetDelta_UnstTime();
    su2double t =  config->GetCurrent_UnstTime();
    u_basis_generator->takeSample(const_cast<su2double*>(base_nodes->GetSolution().data()), t, dt);
  }

  /*--- End collection of data and save POD ---*/

  if (converged) {

    if (!unsteady) {
       // dt is different for each node, so just use a placeholder dt
       su2double dt = base_nodes->GetDelta_Time(0);
       su2double t = dt*TimeIter;
       u_basis_generator->takeSample(const_cast<su2double*>(base_nodes->GetSolution().data()), t, dt);
    }

    if (config->GetKind_PODBasis() == POD_KIND::STATIC) {
      u_basis_generator->writeSnapshot();
    }

    if (rank == MASTER_NODE) std::cout << "Computing SVD" << std::endl;
    int rom_dim = u_basis_generator->getSpatialBasis()->numColumns();

    if (rank == MASTER_NODE) std::cout << "Basis dimension: " << rom_dim << std::endl;
    u_basis_generator->endSamples();

    if (rank == MASTER_NODE) std::cout << "ROM Sampling ended" << std::endl;
  }

#else
  SU2_MPI::Error("SU2 was not compiled with libROM support.", CURRENT_FUNCTION);
#endif

}
