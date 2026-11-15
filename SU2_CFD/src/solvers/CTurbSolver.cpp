/*!
 * \file CTurbSolver.cpp
 * \brief Main subroutines of CTurbSolver class
 * \author F. Palacios, A. Bueno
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

#include "../../include/solvers/CTurbSolver.hpp"
#include "../../../Common/include/parallelization/omp_structure.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../include/solvers/CScalarSolver.inl"

/*--- Explicit instantiation of the parent class of CTurbSolver. ---*/
template class CScalarSolver<CTurbVariable>;

void CTurbSolver::CheckConvectiveScheme(const CConfig* config, const string& equations) {
  switch (config->GetKindConvNumSchemeTurb()) {
    case NO_CONVECTIVE:
      SU2_MPI::Error("Config file is missing the CONV_NUM_METHOD_TURB option.", CURRENT_FUNCTION);
      break;
    case SPACE_UPWIND:
      break;
    default:
      SU2_MPI::Error("Invalid convective scheme for the " + equations + " equations.", CURRENT_FUNCTION);
      break;
  }
}

CTurbSolver::CTurbSolver(CGeometry* geometry, CConfig* config, const CSolver* flowSolver, bool valConservative)
    : CScalarSolver<CTurbVariable>(geometry, config, flowSolver, valConservative, config->GetBoundedTurb()) {
  SU2_ZONE_SCOPED
  /*--- Store if an implicit scheme is used, for use during periodic boundary conditions. ---*/
  SetImplicitPeriodic(config->GetKindTimeIntSchemeTurb() == EULER_IMPLICIT);
}

void CTurbSolver::BCTurboRiemann(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                 unsigned short marker) {
  SU2_ZONE_SCOPED

  string markerTag = config->GetMarkerAllTagBound(marker);

  switch (config->GetKindDataRiemann(markerTag)) {
    case TOTAL_CONDITIONS_PT:
    case STATIC_SUPERSONIC_INFLOW_PT:
    case STATIC_SUPERSONIC_INFLOW_PD:
    case DENSITY_VELOCITY:
      BCInletTurbo(geometry, solverContainer, config, marker);
      break;
    case STATIC_PRESSURE:
      BCOutlet(geometry, solverContainer, config, marker);
      break;
  }
}

void CTurbSolver::BCGiles(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  string markerTag = config->GetMarkerAllTagBound(marker);

  switch (config->GetKindDataGiles(markerTag)) {
    case TOTAL_CONDITIONS_PT:
    case TOTAL_CONDITIONS_PT_1D:
    case DENSITY_VELOCITY:
      BCInletTurbo(geometry, solverContainer, config, marker);
      break;
    case MIXING_IN:
      if (config->GetBoolTurbMixingPlane()) {
        BCInletMixingPlane(geometry, solverContainer, config, marker);
      } else {
        BCInletTurbo(geometry, solverContainer, config, marker);
      }
      break;

    case STATIC_PRESSURE:
    case MIXING_OUT:
    case STATIC_PRESSURE_1D:
    case RADIAL_EQUILIBRIUM:
      BCOutlet(geometry, solverContainer, config, marker);
      break;
  }
}

void CTurbSolver::LoadRestart(CGeometry** geometry, CSolver*** solver, CConfig* config, int iter, bool updateGeo) {
  SU2_ZONE_SCOPED
  /*--- Restart the solution from file information ---*/

  string restartFilename = config->GetSolutionFileName();

  /*--- To make this routine safe to call in parallel most of it can only be executed by one thread. ---*/
  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    /*--- Read the restart data from either an ASCII or binary SU2 file. ---*/

    if (config->GetReadBinaryRestart()) {
      restartFilename = config->GetFilename(restartFilename, ".dat", iter);
      ReadSU2RestartBinary(geometry[MESH_0], config, restartFilename);
    } else {
      restartFilename = config->GetFilename(restartFilename, ".csv", iter);
      ReadSU2RestartASCII(geometry[MESH_0], config, restartFilename);
    }

    /*--- Skip flow variables ---*/

    unsigned short skipVars = nDim + solver[MESH_0][FLOW_SOL]->GetnVar();

    /*--- Adjust the number of solution variables in the incompressible
     restart. We always carry a space in nVar for the energy equation in the
     mean flow solver, but we only write it to the restart if it is active.
     Therefore, we must reduce skipVars here if energy is inactive so that
     the turbulent variables are read correctly. ---*/

    const bool incompressible = (config->GetKindRegime() == EnumRegime::INCOMPRESSIBLE);
    const bool energy = config->GetEnergyEquation();
    const bool weaklyCoupledHeat = config->GetWeaklyCoupledHeat();

    if (incompressible && ((!energy) && (!weaklyCoupledHeat))) skipVars--;

    /*--- Compute how many turbulence variables are present in the restart file. ---*/

    unsigned short nVarInRestart = restartVars[1] - skipVars;
    if (nVarInRestart > nVar) nVarInRestart = nVar;

    /*--- Load data from the restart into correct containers. ---*/

    unsigned long counter = 0;
    for (auto iPointGlobal = 0ul; iPointGlobal < geometry[MESH_0]->GetGlobalNPointDomain(); iPointGlobal++) {
      /*--- Retrieve local index. If this node from the restart file lives
       on the current processor, we will load and instantiate the vars. ---*/

      const auto iPointLocal = geometry[MESH_0]->GetGlobalToLocalPoint(iPointGlobal);

      if (iPointLocal > -1) {
        /*--- We need to store this point's data, so jump to the correct
         offset in the buffer of data from the restart file and load it. ---*/

        const auto index = counter * restartVars[1] + skipVars;
        for (auto iVar = 0u; iVar < nVarInRestart; iVar++)
          nodes->SetSolution(iPointLocal, iVar, restartData[index + iVar]);
        for (auto iVar = nVarInRestart; iVar < nVar; iVar++) nodes->SetSolution(iPointLocal, iVar, 0.0);

        /*--- Increment the overall counter for how many points have been loaded. ---*/
        counter++;
      }
    }

    /*--- Detect a wrong solution file ---*/

    if (counter != nPointDomain) {
      SU2_MPI::Error(string("The solution file ") + restartFilename + string(" does not match with the mesh file!\n") +
                         string("This can be caused by empty lines at the end of the file."),
                     CURRENT_FUNCTION);
    }

  }  // end safe global access, pre and postprocessing are thread-safe.
  END_SU2_OMP_SAFE_GLOBAL_ACCESS

  /*--- MPI solution and compute the eddy viscosity ---*/

  solver[MESH_0][TURB_SOL]->InitiateComms(geometry[MESH_0], config, MpiQuantities::SOLUTION);
  solver[MESH_0][TURB_SOL]->CompleteComms(geometry[MESH_0], config, MpiQuantities::SOLUTION);

  /*--- For turbulent+species simulations the solver Pre-/Postprocessing is done by the species solver. ---*/
  if (config->GetKindSpeciesModel() == SpeciesModel::NONE && config->GetKindTransModel() == TurbTransModel::NONE) {
    solver[MESH_0][FLOW_SOL]->Preprocessing(geometry[MESH_0], solver[MESH_0], config, MESH_0, NO_RK_ITER,
                                            RUNTIME_FLOW_SYS, true);
    solver[MESH_0][TURB_SOL]->Postprocessing(geometry[MESH_0], solver[MESH_0], config, MESH_0);
  }

  /*--- Interpolate the solution down to the coarse multigrid levels ---*/

  for (auto iMesh = 1u; iMesh <= config->GetnMGLevels(); iMesh++) {
    MultigridRestriction(*geometry[iMesh - 1], solver[iMesh - 1][TURB_SOL]->GetNodes()->GetSolution(), *geometry[iMesh],
                         solver[iMesh][TURB_SOL]->GetNodes()->GetSolution());
    solver[iMesh][TURB_SOL]->InitiateComms(geometry[iMesh], config, MpiQuantities::SOLUTION);
    solver[iMesh][TURB_SOL]->CompleteComms(geometry[iMesh], config, MpiQuantities::SOLUTION);

    if (config->GetKindSpeciesModel() == SpeciesModel::NONE) {
      /*--- The following is done by the species solver if active ---*/
      solver[iMesh][FLOW_SOL]->Preprocessing(geometry[iMesh], solver[iMesh], config, iMesh, NO_RK_ITER,
                                             RUNTIME_FLOW_SYS, true);
      solver[iMesh][TURB_SOL]->Postprocessing(geometry[iMesh], solver[iMesh], config, iMesh);
    }

    /*--- Overwrite coarse-level eddy viscosity to ensure restart reproducibility. ---*/
    SU2_OMP_FOR_STAT(roundUpDiv(geometry[iMesh]->GetnPointDomain(), omp_get_num_threads()))
    for (auto iPoint = 0ul; iPoint < geometry[iMesh]->GetnPointDomain(); iPoint++) {
      su2double areaParent = geometry[iMesh]->nodes->GetVolume(iPoint);
      su2double eddyVisc = 0.0;
      for (auto iChildren = 0u; iChildren < geometry[iMesh]->nodes->GetnChildrenCV(iPoint); iChildren++) {
        auto pointFine = geometry[iMesh]->nodes->GetChildrenCV(iPoint, iChildren);
        su2double areaChildren = geometry[iMesh - 1]->nodes->GetVolume(pointFine);
        eddyVisc += solver[iMesh - 1][TURB_SOL]->GetNodes()->GetmuT(pointFine) * areaChildren / areaParent;
      }
      solver[iMesh][TURB_SOL]->GetNodes()->SetmuT(iPoint, eddyVisc);
    }
    END_SU2_OMP_FOR

    /*--- Zero eddy viscosity at viscous walls. ---*/
    for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
      if (config->GetViscousWall(iMarker)) {
        SU2_OMP_FOR_STAT(32)
        for (auto iVertex = 0ul; iVertex < geometry[iMesh]->nVertex[iMarker]; iVertex++) {
          auto pointCoarse = geometry[iMesh]->vertex[iMarker][iVertex]->GetNode();
          solver[iMesh][TURB_SOL]->GetNodes()->SetmuT(pointCoarse, 0.0);
        }
        END_SU2_OMP_FOR
      }
    }

    /*--- Communicate the restricted eddy viscosity. ---*/
    solver[iMesh][TURB_SOL]->InitiateComms(geometry[iMesh], config, MpiQuantities::SOLUTION_EDDY);
    solver[iMesh][TURB_SOL]->CompleteComms(geometry[iMesh], config, MpiQuantities::SOLUTION_EDDY);
  }

  /*--- Go back to single threaded execution. ---*/
  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    /*--- Delete the class memory that is used to load the restart. ---*/

    restartVars = decltype(restartVars){};
    restartData = decltype(restartData){};
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS
}

void CTurbSolver::ImposeFixedValues(const CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED
  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  /*--- Check whether turbulence quantities are fixed to far-field values on a half-plane. ---*/
  if (config->GetTurbFixedValues()) {
    /*--- Form normalized far-field velocity ---*/
    const su2double* velocityInf = config->GetVelocityFreeStreamND();
    su2double velmagInf = GeometryToolbox::Norm(nDim, velocityInf);
    if (velmagInf == 0)
      SU2_MPI::Error("Far-field velocity is zero, cannot fix turbulence quantities to inflow values.",
                     CURRENT_FUNCTION);
    su2double unitVelocityInf[MAXNDIM];
    for (unsigned short iDim = 0; iDim < nDim; iDim++) unitVelocityInf[iDim] = velocityInf[iDim] / velmagInf;

    SU2_OMP_FOR_DYN(omp_chunk_size)
    for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
      if (GeometryToolbox::DotProduct(nDim, geometry->nodes->GetCoord(iPoint), unitVelocityInf) <
          config->GetTurbFixedValuesMaxScalarProd()) {
        /*--- Set the solution values and zero the residual ---*/
        nodes->SetSolutionOld(iPoint, solutionInf);
        nodes->SetSolution(iPoint, solutionInf);
        linSysRes.SetBlockZero(iPoint);
        if (implicit) {
          /*--- Change rows of the Jacobian (includes 1 in the diagonal) ---*/
          for (unsigned long iVar = 0; iVar < nVar; iVar++) jacobian.DeleteValsRowi(iPoint, iVar);
        }
      }
    }
    END_SU2_OMP_FOR
  }
}

unsigned long CTurbSolver::RegisterSolutionExtra(bool input, const CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Register muT as input/output of a RANS iteration. ---*/
  nodes->RegisterEddyViscosity(input);

  /*--- We don't need to save adjoint values for muT. ---*/
  return 0;
}

void CTurbSolver::ComputeUnderRelaxationFactorHelper(CSolver** solverContainer, su2double allowableRatio) {
  SU2_ZONE_SCOPED

  /* Loop over the solution update given by relaxing the linear
   system for this nonlinear iteration. */

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
    su2double localUnderRelaxation = 1.0;

    for (unsigned short iVar = 0; iVar < nVar; iVar++) {
      su2double currentSol = nodes->GetSolution(iPoint, iVar);
      if (conservative) {
        /* Need to multiply by density if this is a conservative variable */
        currentSol *= solverContainer[FLOW_SOL]->GetNodes()->GetDensity(iPoint);
      }

      su2double ratio = fabs(linSysSol(iPoint, iVar) / (currentSol + EPS));

      /* We impose a limit on the maximum percentage that the
      turbulence variables can change over a nonlinear iteration. */
      if (ratio > allowableRatio) {
        localUnderRelaxation = min(allowableRatio / ratio, localUnderRelaxation);
      }
    }

    /* Threshold the relaxation factor in the event that there is
     a very small value. This helps avoid catastrophic crashes due
     to non-realizable states by canceling the update. */

    if (localUnderRelaxation < 1e-10) localUnderRelaxation = 0.0;

    /* Store the under-relaxation factor for this point. */

    nodes->SetUnderRelaxation(iPoint, localUnderRelaxation);
  }
  END_SU2_OMP_FOR
}
