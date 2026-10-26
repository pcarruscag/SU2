/*!
 * \file CSlidingInterface.cpp
 * \brief Declaration and inlines of the class to transfer conservative variables
 *        from a generic zone into another
 * \author G. Gori Politecnico di Milano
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

#include "../../../include/interfaces/cfd/CSlidingInterface.hpp"
#include "../../../../Common/include/CConfig.hpp"
#include "../../../../Common/include/geometry/CGeometry.hpp"
#include "../../../include/solvers/CSolver.hpp"
#include "../../../../Common/include/toolboxes/geometry_toolbox.hpp"

CSlidingInterface::CSlidingInterface(unsigned short valNVar, unsigned short nConst) : CInterface() {
  physicalConstants = new su2double[nConst]();
  donorVariable = new su2double[valNVar]();
  targetVariable = new su2double[valNVar + 1]();

  valAggregated = false;

  nVar = valNVar;
  interfaceType = EnumTransfer::SLIDING_INTERFACE;
}

void CSlidingInterface::GetDonorVelocityRotatingFrame(const CConfig* donorConfig, CGeometry* donorGeometry,
                                                      const CConfig* targetConfig, CGeometry* targetGeometry) {
  /*--- Rotate the velocity for rotating frame. ---*/
  if (donorConfig->GetRotatingFrame() == YES) {
    unsigned short nDim = donorGeometry->GetnDim();

    su2double theta, phi, psi;
    su2double oriVel[3] = {0.0, 0.0, 0.0};
    su2double rotVel[3] = {0.0, 0.0, 0.0};
    su2double rotMatrix[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
    su2double omega[3] = {0.0, 0.0, 0.0};
    const su2double zeros[3] = {0.0};
    su2double dt = donorConfig->GetDeltaUnstTimeND();
    unsigned long timeIter = donorConfig->GetTimeIter();
    for (unsigned short iDim = 0; iDim < 3; iDim++) {
      omega[iDim] = donorConfig->GetRotationRate(iDim) / donorConfig->GetOmegaRef();
    }

    /*--- Compute the rotation matrix. Note that the implicit
     ordering is rotation about the x-axis, y-axis, then z-axis. ---*/
    theta = omega[0] * dt * timeIter;
    phi = omega[1] * dt * timeIter;
    psi = omega[2] * dt * timeIter;
    GeometryToolbox::RotationMatrix(theta, phi, psi, rotMatrix);

    /*--- Velocities before rotating. ---*/
    for (unsigned short iDim = 0; iDim < nDim; ++iDim) oriVel[iDim] = donorVariable[iDim + 1];

    /*--- Compute transformed velocities. ---*/
    GeometryToolbox::Rotate(rotMatrix, zeros, oriVel, rotVel);

    /*--- Set the rotated velocity. ---*/
    for (unsigned short iDim = 0; iDim < nDim; iDim++) {
      donorVariable[iDim + 1] = rotVel[iDim];
    }
  }

  if (targetConfig->GetRotatingFrame() == YES) {
    unsigned short nDim = targetGeometry->GetnDim();

    su2double theta, phi, psi;
    su2double oriVel[3] = {0.0, 0.0, 0.0};
    su2double rotVel[3] = {0.0, 0.0, 0.0};
    su2double rotMatrix[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
    su2double omega[3] = {0.0, 0.0, 0.0};
    const su2double zeros[3] = {0.0};
    su2double dt = targetConfig->GetDeltaUnstTimeND();
    unsigned long timeIter = targetConfig->GetTimeIter();
    for (unsigned short iDim = 0; iDim < 3; iDim++) {
      omega[iDim] = -targetConfig->GetRotationRate(iDim) / targetConfig->GetOmegaRef();
    }

    /*--- Compute the rotation matrix. Note that the implicit
     ordering is rotation about the x-axis, y-axis, then z-axis. ---*/
    theta = omega[0] * dt * timeIter;
    phi = omega[1] * dt * timeIter;
    psi = omega[2] * dt * timeIter;
    GeometryToolbox::RotationMatrix(theta, phi, psi, rotMatrix);

    /*--- Velocities before rotating. ---*/
    for (unsigned short iDim = 0; iDim < nDim; ++iDim) oriVel[iDim] = donorVariable[iDim + 1];

    /*--- Compute transformed velocities. ---*/
    GeometryToolbox::Rotate(rotMatrix, zeros, oriVel, rotVel);

    /*--- Set the rotated velocity. ---*/
    for (unsigned short iDim = 0; iDim < nDim; iDim++) {
      donorVariable[iDim + 1] = rotVel[iDim];
    }
  }
}

void CSlidingInterface::GetDonorVariable(CSolver* donorSolution, CGeometry* donorGeometry, const CConfig* donorConfig,
                                         unsigned long markerDonor, unsigned long vertexDonor,
                                         unsigned long pointDonor) {
  const auto nDonorVar = donorSolution->GetnPrimVar();
  /// TODO: Replace with approach compatible with any number of variables (e.g. encapsulate in a "solver info" object).
  const bool turbulent = nDonorVar <= 2;
  if (turbulent) {
    /*---  For turbulent solver retrieve solution variables and set then as the donor variables. ---*/
    for (unsigned short iVar = 0; iVar < nDonorVar; iVar++) {
      donorVariable[iVar] = donorSolution->GetNodes()->GetSolution(pointDonor, iVar);
    }
  } else {
    /*---  For flow solver retrieve primitive variables and set them as the donor variables. ---*/
    for (unsigned short iVar = 0; iVar < nDonorVar; iVar++) {
      donorVariable[iVar] = donorSolution->GetNodes()->GetPrimitive(pointDonor, iVar);
    }
  }
}

void CSlidingInterface::InitializeTargetVariable(CSolver* targetSolution, unsigned long markerTarget,
                                                 unsigned long vertexTarget, unsigned short nDonorPoints) {
  targetSolution->SetnSlidingStates(markerTarget, vertexTarget, nDonorPoints);  // This is to allocate
  targetSolution->SetSlidingStateStructure(markerTarget, vertexTarget);
  targetSolution->SetnSlidingStates(markerTarget, vertexTarget, 0);  // Reset counter to 0
}

void CSlidingInterface::SetTargetVariable(CSolver* targetSolution, CGeometry* targetGeometry,
                                          const CConfig* targetConfig, unsigned long markerTarget,
                                          unsigned long vertexTarget, unsigned long pointTarget) {
  unsigned short iVar, iDonorVertex, nTargetVar;
  nTargetVar = targetSolution->GetnPrimVar();
  /*--- Set the Sliding solution with the value of the Target Variable ---*/

  iDonorVertex = targetSolution->GetnSlidingStates(markerTarget, vertexTarget);

  for (iVar = 0; iVar < nTargetVar + 1; iVar++)
    targetSolution->SetSlidingState(markerTarget, vertexTarget, iVar, iDonorVertex, targetVariable[iVar]);

  targetSolution->SetnSlidingStates(markerTarget, vertexTarget, iDonorVertex + 1);
}
