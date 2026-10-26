/*!
 * \file CSingleGridIntegration.cpp
 * \brief Single (fine) grid integration class implementation.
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

#include "../../include/integration/CSingleGridIntegration.hpp"
#include "../../../Common/include/parallelization/omp_structure.hpp"


CSingleGridIntegration::CSingleGridIntegration() : CIntegration() { }

void CSingleGridIntegration::SingleGridIteration(CGeometry ****geometry, CSolver *****solverContainer,
                                                  CNumerics ******numericsContainer, CConfig **config,
                                                  unsigned short runTimeEqSystem, unsigned short iZone,
                                                  unsigned short iInst) {
  SU2_ZONE_SCOPED

  const unsigned short solverPosition = config[iZone]->GetContainerPosition(runTimeEqSystem);

  /*--- Start an OpenMP parallel region covering the entire iteration. ---*/

  SU2_OMP_PARALLEL_(if(solverContainer[iZone][iInst][MESH_0][solverPosition]->GetHasHybridParallel()))
  {

  unsigned short finestMesh = config[iZone]->GetFinestMesh();

  CGeometry* geometryFine = geometry[iZone][iInst][finestMesh];
  CSolver** solversFine = solverContainer[iZone][iInst][finestMesh];

  /*--- CFL scaling of turbulence during the warmpup phase if FMG. ---*/
  if ((runTimeEqSystem == RUNTIME_TURB_SYS) && (finestMesh != MESH_0)) {
    const su2double turbReduction = SU2_TYPE::GetValue(config[iZone]->GetCFLRedCoeffTurb());
    const su2double turbCFL = SU2_TYPE::GetValue(config[iZone]->GetCFL(finestMesh)) * turbReduction;
    auto* turbSolver = solversFine[solverPosition];

    SU2_OMP_SAFE_GLOBAL_ACCESS(turbSolver->SetCFLLocalStats(turbCFL);)
    SU2_OMP_FOR_STAT(roundUpDiv(geometryFine->GetnPoint(), omp_get_num_threads()))
    for (auto iPoint = 0ul; iPoint < geometryFine->GetnPoint(); ++iPoint) {
      turbSolver->GetNodes()->SetLocalCFL(iPoint, turbCFL);
    }
    END_SU2_OMP_FOR
  }

  /*--- Preprocessing ---*/

  solversFine[solverPosition]->Preprocessing(geometryFine, solversFine, config[iZone],
                                               finestMesh, 0, runTimeEqSystem, false);

  /*--- Set the old solution ---*/

  solversFine[solverPosition]->SetOldSolution();

  /*--- Time step evaluation ---*/

  solversFine[solverPosition]->SetTimeStep(geometryFine, solversFine, config[iZone],
                                              finestMesh, config[iZone]->GetTimeIter());

  /*--- Space integration ---*/

  SpaceIntegration(geometryFine, solversFine,
                    numericsContainer[iZone][iInst][finestMesh][solverPosition],
                    config[iZone], finestMesh, NO_RK_ITER, runTimeEqSystem);

  /*--- Time integration ---*/

  TimeIntegration(geometryFine, solversFine, config[iZone], NO_RK_ITER, runTimeEqSystem);

  /*--- Postprocessing ---*/

  solversFine[solverPosition]->Postprocessing(geometryFine, solversFine, config[iZone], finestMesh);

  if (runTimeEqSystem == RUNTIME_HEAT_SYS) {
    SU2_OMP_SAFE_GLOBAL_ACCESS(solversFine[HEAT_SOL]->HeatFluxes(geometryFine, solversFine, config[iZone]);)
  }

  /*--- Copy the turbulence or species variables to the coarse levels ---*/

  if (runTimeEqSystem == RUNTIME_TURB_SYS || runTimeEqSystem == RUNTIME_SPECIES_SYS) {

    for (unsigned short iMesh = finestMesh; iMesh < config[iZone]->GetnMGLevels(); iMesh++) {

      SetRestrictedSolution(runTimeEqSystem,
                             solverContainer[iZone][iInst][iMesh][solverPosition],
                             solverContainer[iZone][iInst][iMesh+1][solverPosition],
                             geometry[iZone][iInst][iMesh],
                             geometry[iZone][iInst][iMesh+1],
                             config[iZone]);

      if (runTimeEqSystem == RUNTIME_SPECIES_SYS) {
        /*--- The flow solver on the coarse level needs the species gradient for the enthalpy diffusion. ---*/
        CSolver* speciesCoarse = solverContainer[iZone][iInst][iMesh+1][solverPosition];
        CGeometry* geometryCoarse = geometry[iZone][iInst][iMesh+1];
        switch (config[iZone]->GetKindGradientMethod()) {
          case GREEN_GAUSS: speciesCoarse->SetSolutionGradientGG(geometryCoarse, config[iZone], -1); break;
          case WEIGHTED_LEAST_SQUARES: speciesCoarse->SetSolutionGradientLS(geometryCoarse, config[iZone], -1); break;
          default: break;
        }
      }

      if (runTimeEqSystem == RUNTIME_TURB_SYS) {
        SetRestrictedEddyVisc(runTimeEqSystem,
                               solverContainer[iZone][iInst][iMesh][solverPosition],
                               solverContainer[iZone][iInst][iMesh+1][solverPosition],
                               geometry[iZone][iInst][iMesh],
                               geometry[iZone][iInst][iMesh+1],
                               config[iZone]);
      }
    }

  }

  }
  END_SU2_OMP_PARALLEL
}

void CSingleGridIntegration::SetRestrictedSolution(unsigned short runTimeEqSystem, CSolver *solFine, CSolver *solCoarse,
                                                    CGeometry *geoFine, CGeometry *geoCoarse, CConfig *config) {
  SU2_ZONE_SCOPED

  CSolver::MultigridRestriction(*geoFine, solFine->GetNodes()->GetSolution(),
                                *geoCoarse, solCoarse->GetNodes()->GetSolution());
  solCoarse->InitiateComms(geoCoarse, config, MpiQuantities::SOLUTION);
  solCoarse->CompleteComms(geoCoarse, config, MpiQuantities::SOLUTION);
}

void CSingleGridIntegration::SetRestrictedEddyVisc(unsigned short runTimeEqSystem, CSolver *solFine, CSolver *solCoarse,
                                                    CGeometry *geoFine, CGeometry *geoCoarse, CConfig *config) {
  SU2_ZONE_SCOPED

  unsigned long iVertex, pointFine, pointCoarse;
  unsigned short iMarker, iChildren;
  su2double areaParent, areaChildren, eddyViscFine, eddyVisc;

  /*--- Compute coarse Eddy Viscosity from fine solution ---*/

  SU2_OMP_FOR_STAT(roundUpDiv(geoCoarse->GetnPointDomain(), omp_get_num_threads()))
  for (pointCoarse = 0; pointCoarse < geoCoarse->GetnPointDomain(); pointCoarse++) {

    areaParent = geoCoarse->nodes->GetVolume(pointCoarse);

    eddyVisc = 0.0;

    for (iChildren = 0; iChildren < geoCoarse->nodes->GetnChildrenCV(pointCoarse); iChildren++) {
      pointFine = geoCoarse->nodes->GetChildrenCV(pointCoarse, iChildren);
      areaChildren = geoFine->nodes->GetVolume(pointFine);
      eddyViscFine = solFine->GetNodes()->GetmuT(pointFine);
      eddyVisc += eddyViscFine*areaChildren/areaParent;
    }

    solCoarse->GetNodes()->SetmuT(pointCoarse,eddyVisc);

  }
  END_SU2_OMP_FOR

  /*--- Update solution at the no slip wall boundary, only the first
   variable (nu_tilde -in SA and SA_NEG- and k -in SST-), to guarantee that the eddy viscoisty
   is zero on the surface ---*/

  for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetViscousWall(iMarker)) {
      SU2_OMP_FOR_STAT(32)
      for (iVertex = 0; iVertex < geoCoarse->nVertex[iMarker]; iVertex++) {
        pointCoarse = geoCoarse->vertex[iMarker][iVertex]->GetNode();
        solCoarse->GetNodes()->SetmuT(pointCoarse,0.0);
      }
      END_SU2_OMP_FOR
    }
  }

  /*--- MPI the new interpolated solution (this also includes the eddy viscosity) ---*/

  solCoarse->InitiateComms(geoCoarse, config, MpiQuantities::SOLUTION_EDDY);
  solCoarse->CompleteComms(geoCoarse, config, MpiQuantities::SOLUTION_EDDY);

}
