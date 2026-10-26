/*!
 * \file python_wrapper_structure.cpp
 * \brief Driver subroutines that are used by the Python wrapper. Those routines are usually called from an external
 * Python environment. \author D. Thomas \version 8.5.0 "Harrier"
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

#include "../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../include/drivers/CDriver.hpp"
#include "../include/drivers/CSinglezoneDriver.hpp"

void CDriver::PreprocessPythonInterface(CConfig** config, CGeometry**** geometry, CSolver***** solver) {
  int rank = MASTER_NODE;
  SU2_MPI::CommRank(SU2_MPI::GetComm(), &rank);

  /*--- Initialize boundary conditions customization, this is achieved through the Python wrapper. --- */
  for (iZone = 0; iZone < nZone; iZone++) {
    if (config[iZone]->GetnMarkerPyCustom() > 0) {
      if (rank == MASTER_NODE) {
        cout << "----------------- Python Interface Preprocessing ( Zone " << iZone << " ) -----------------\n";
        cout << "Setting customized boundary conditions for zone " << iZone << endl;
      }
      for (iMesh = 0; iMesh <= config[iZone]->GetnMGLevels(); iMesh++) {
        geometry[iZone][INST_0][iMesh]->SetCustomBoundary(config[iZone]);
      }
      geometry[iZone][INST_0][MESH_0]->UpdateCustomBoundaryConditions(geometry[iZone][INST_0], config[iZone]);

      if (solver[iZone][INST_0][MESH_0][FLOW_SOL]) {
        solver[iZone][INST_0][MESH_0][FLOW_SOL]->UpdateCustomBoundaryConditions(geometry[iZone][INST_0],
                                                                                solver[iZone][INST_0], config[iZone]);
      }
    }
  }
}

//////////////////////////////////////////////////////////////////////////////////
/* Functions to obtain global parameters from SU2 (time steps, delta t, etc.)   */
//////////////////////////////////////////////////////////////////////////////////

unsigned long CDriver::GetNumberTimeIter() const { return configContainer[selectedZone]->GetnTimeIter(); }

passivedouble CDriver::GetDensityFreeStreamND() const {
  return SU2_TYPE::GetValue(configContainer[selectedZone]->GetDensityFreeStreamND());
}

passivedouble CDriver::GetForceRef() const { return SU2_TYPE::GetValue(configContainer[selectedZone]->GetForceRef()); }

unsigned long CDriver::GetTimeIter() const { return timeIter; }

passivedouble CDriver::GetUnsteadyTimeStep() const {
  return SU2_TYPE::GetValue(configContainer[selectedZone]->GetTimeStep());
}

string CDriver::GetSurfaceFileName() const { return configContainer[selectedZone]->GetSurfCoeffFileName(); }

////////////////////////////////////////////////////////////////////////////////
/* Functions related to the management of markers                             */
////////////////////////////////////////////////////////////////////////////////

void CDriver::SetHeatSourcePosition(passivedouble alpha, passivedouble posX, passivedouble posY, passivedouble posZ) {
  CSolver* solver = solverContainer[selectedZone][INST_0][MESH_0][RAD_SOL];

  configContainer[selectedZone]->SetHeatSourceRotZ(alpha);
  configContainer[selectedZone]->SetHeatSourceCenter(posX, posY, posZ);

  solver->SetVolumetricHeatSource(geometryContainer[selectedZone][INST_0][MESH_0], configContainer[selectedZone]);
}

void CDriver::SetInletAngle(unsigned short iMarker, passivedouble alpha) {
  const su2double alphaRad = alpha * PI_NUMBER / 180.0;

  const auto* geometry = geometryContainer[selectedZone][INST_0][MESH_0];
  auto* flowSolver = solverContainer[selectedZone][INST_0][MESH_0][FLOW_SOL];

  for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; ++iVertex) {
    flowSolver->SetInletFlowDir(iMarker, iVertex, 0, cos(alphaRad));
    flowSolver->SetInletFlowDir(iMarker, iVertex, 1, sin(alphaRad));
    if (geometry->GetnDim() == 3) flowSolver->SetInletFlowDir(iMarker, iVertex, 2, 0);
  }
}

void CDriver::SetFarFieldAoA(const passivedouble aoA) {
  configContainer[selectedZone]->SetAoA(aoA);
  solverContainer[selectedZone][INST_0][MESH_0][FLOW_SOL]->UpdateFarfieldVelocity(configContainer[selectedZone]);
}

void CDriver::SetFarFieldAoS(const passivedouble aoS) {
  configContainer[selectedZone]->SetAoS(aoS);
  solverContainer[selectedZone][INST_0][MESH_0][FLOW_SOL]->UpdateFarfieldVelocity(configContainer[selectedZone]);
}

/////////////////////////////////////////////////////////////////////////////////////////////////////////////////
/* Functions related to simulation control, high level functions (reset convergence, set initial mesh, etc.)   */
/////////////////////////////////////////////////////////////////////////////////////////////////////////////////

void CSinglezoneDriver::SetInitialMesh() {
  DynamicMeshUpdate(0);

  SU2_OMP_PARALLEL {
    for (auto iMesh = 0u; iMesh <= mainConfig->GetnMGLevels(); iMesh++) {
      SU2_OMP_FOR_STAT(roundUpDiv(geometryContainer[selectedZone][INST_0][iMesh]->GetnPoint(), omp_get_max_threads()))
      for (auto iPoint = 0ul; iPoint < geometryContainer[selectedZone][INST_0][iMesh]->GetnPoint(); iPoint++) {
        /*--- Overwrite fictitious velocities. ---*/
        su2double gridVel[3] = {0.0, 0.0, 0.0};

        /*--- Set the grid velocity for this coarse node. ---*/
        geometryContainer[selectedZone][INST_0][iMesh]->nodes->SetGridVel(iPoint, gridVel);
      }
      END_SU2_OMP_FOR
      /*--- Push back the volume. ---*/
      geometryContainer[selectedZone][INST_0][iMesh]->nodes->SetVolumeN();
      geometryContainer[selectedZone][INST_0][iMesh]->nodes->SetVolumeNM1();
    }
    /*--- Push back the solution so that there is no fictitious velocity at the next step. ---*/
    solverContainer[selectedZone][INST_0][MESH_0][MESH_SOL]->GetNodes()->SetSolutionTimeN();
    solverContainer[selectedZone][INST_0][MESH_0][MESH_SOL]->GetNodes()->SetSolutionTimeN1();
  }
  END_SU2_OMP_PARALLEL
}

void CDriver::BoundaryConditionsUpdate() {
  int rank = MASTER_NODE;

  SU2_MPI::CommRank(SU2_MPI::GetComm(), &rank);

  if (rank == MASTER_NODE) cout << "Updating boundary conditions." << endl;
  for (auto iZone = 0u; iZone < nZone; iZone++) {
    geometryContainer[iZone][INST_0][MESH_0]->UpdateCustomBoundaryConditions(geometryContainer[iZone][INST_0],
                                                                             configContainer[iZone]);
  }
}

////////////////////////////////////////////////////////////////////////////////
/* Functions related to dynamic mesh */
////////////////////////////////////////////////////////////////////////////////

void CDriver::SetTranslationRate(passivedouble xDot, passivedouble yDot, passivedouble zDot) {
  mainConfig->SetTranslationRate(0, xDot);
  mainConfig->SetTranslationRate(1, yDot);
  mainConfig->SetTranslationRate(2, zDot);
}

void CDriver::SetRotationRate(passivedouble rotX, passivedouble rotY, passivedouble rotZ) {
  mainConfig->SetRotationRate(0, rotX);
  mainConfig->SetRotationRate(1, rotY);
  mainConfig->SetRotationRate(2, rotZ);
}

void CDriver::SetMarkerRotationRate(unsigned short iMarker, passivedouble rotX, passivedouble rotY,
                                    passivedouble rotZ) {
  configContainer[selectedZone]->SetMarkerRotationRate(iMarker, 0, rotX);
  configContainer[selectedZone]->SetMarkerRotationRate(iMarker, 1, rotY);
  configContainer[selectedZone]->SetMarkerRotationRate(iMarker, 2, rotZ);
}

void CDriver::SetMarkerTranslationRate(unsigned short iMarker, passivedouble velX, passivedouble velY,
                                       passivedouble velZ) {
  configContainer[selectedZone]->SetMarkerTranslationRate(iMarker, 0, velX);
  configContainer[selectedZone]->SetMarkerTranslationRate(iMarker, 1, velY);
  configContainer[selectedZone]->SetMarkerTranslationRate(iMarker, 2, velZ);
}
