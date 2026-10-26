/*!
 * \file CNEMONSSolver.cpp
 * \brief Headers of the CNEMONSSolver class
 * \author S. R. Copeland, F. Palacios, W. Maier.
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

#include "../../include/solvers/CNEMONSSolver.hpp"
#include "../../include/variables/CNEMONSVariable.hpp"
#include "../../../Common/include/toolboxes/printing_toolbox.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../include/solvers/CFVMFlowSolverBase.inl"

/*--- Explicit instantiation of the parent class of CNEMOEulerSolver,
 *    to spread the compilation over two cpp files. ---*/
template class CFVMFlowSolverBase<CNEMOEulerVariable, EnumRegime::COMPRESSIBLE>;

CNEMONSSolver::CNEMONSSolver(CGeometry *geometry, CConfig *config, unsigned short iMesh) :
               CNEMOEulerSolver(geometry, config, iMesh, true) {
  SU2_ZONE_SCOPED

  viscosityInf      = config->GetViscosityFreeStreamND();
  prandtlLam        = config->GetPrandtlLam();
  prandtlTurb       = config->GetPrandtlTurb();

  /*--- Initialize the secondary values for direct derivative approximations ---*/
  switch(config->GetDirectDiff()) {
    case D_VISCOSITY:
      SU2_TYPE::SetDerivative(viscosityInf, 1.0);
      break;
    default:
      /*--- Already done upstream. ---*/
      break;
  }

}

void CNEMONSSolver::Preprocessing(CGeometry *geometry, CSolver **solverContainer, CConfig *config, unsigned short iMesh,
                              unsigned short iRKStep, unsigned short runTimeEqSystem, bool output) {
  SU2_ZONE_SCOPED

  const auto innerIter = config->GetInnerIter();
  const bool limiter = (config->GetKindSlopeLimitFlow() != LIMITER::NONE) && (innerIter <= config->GetLimiterIter());
  const bool vanAlbada = config->GetKindSlopeLimitFlow() == LIMITER::VAN_ALBADA_EDGE;
  const bool muscl = config->GetMUSCLFlow() && (iMesh == MESH_0);
  const bool center = config->GetKindConvNumSchemeFlow() == SPACE_CENTERED;
  const bool wallFunctions = config->GetWallFunctions();

  /*--- Common preprocessing steps (implemented by CNEMOEulerSolver) ---*/

  CommonPreprocessing(geometry, solverContainer, config, iMesh, iRKStep, runTimeEqSystem, output);

  /*--- Compute gradient for MUSCL reconstruction. ---*/

  if (config->GetReconstructionGradientRequired() && muscl && !center) {
    switch (config->GetKindGradientMethodRecon()) {
      case GREEN_GAUSS:
        SetPrimitiveGradientGG(geometry, config, true); break;
      case LEAST_SQUARES:
      case WEIGHTED_LEAST_SQUARES:
        SetPrimitiveGradientLS(geometry, config, true); break;
      default: break;
    }
  }

  /*--- Compute gradient of the primitive variables ---*/

  if (config->GetKindGradientMethod() == GREEN_GAUSS) {
    SetPrimitiveGradientGG(geometry, config);
  }
  else if (config->GetKindGradientMethod() == WEIGHTED_LEAST_SQUARES) {
    SetPrimitiveGradientLS(geometry, config);
  }

  /*--- Compute the limiters ---*/

  if (muscl && !center && limiter && !vanAlbada && !output) {
    SetPrimitiveLimiter(geometry, config);
  }

  /*--- Compute vorticity and strain mag. ---*/

  if (output) ComputeVorticityAndStrainMag(*config, geometry, iMesh);

  /*--- Compute the TauWall from the wall functions ---*/

  if (wallFunctions) {
    SetTauWallWF(geometry, solverContainer, config);
  }
}

unsigned long CNEMONSSolver::SetPrimitiveVariables(CSolver **solverContainer,CConfig *config, bool output) {
  SU2_ZONE_SCOPED

  /*--- Number of non-physical points, local to the thread, needs
   *    further reduction if function is called in parallel ---*/
  unsigned long nonPhysicalPoints = 0;

  const TurbModel turbModel = config->GetKindTurbModel();
  //const bool tkeNeeded = (turbModel == TURB_MODEL::SST);

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0ul; iPoint < nPoint; iPoint ++) {

    /*--- Retrieve the value of the kinetic energy (if needed). ---*/

    su2double eddyVisc = 0.0; //su2double turb_ke = 0.0;

    if (turbModel != TurbModel::NONE && solverContainer[TURB_SOL] != nullptr) {
      eddyVisc = solverContainer[TURB_SOL]->GetNodes()->GetmuT(iPoint);
      //if (tkeNeeded) turb_ke = solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint,0);

      nodes->SetEddyViscosity(iPoint, eddyVisc);
    }

    /*--- Compressible flow, primitive variables. ---*/

    bool nonphysical = nodes->SetPrimVar(iPoint,fluidModel);

    /* Check for non-realizable states for reporting. */

    nonPhysicalPoints += nonphysical;

  }
  END_SU2_OMP_FOR
  return nonPhysicalPoints;
}

void CNEMONSSolver::SetPrimitiveGradientGG(CGeometry *geometry, const CConfig *config, bool reconstruction) {
  SU2_ZONE_SCOPED

  auto& gradient = reconstruction ? nodes->GetGradientReconstruction() : nodes->GetGradientPrimitive();
  const auto comm = reconstruction? MpiQuantities::PRIMITIVE_GRAD_REC : MpiQuantities::PRIMITIVE_GRADIENT;
  const auto commPer = reconstruction? PERIODIC_PRIM_GG_R : PERIODIC_PRIM_GG;

  /*--- Get indices of species & mixture density ---*/
  const unsigned short rhosIndex = nodes->GetRhosIndex();
  const unsigned short rhoIndex  = nodes->GetRhoIndex();

  /*--- Modify species density to mass concentration ---*/
  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    su2double primitivesAux[MAXNVAR] = {0.0};
    for (auto iVar = 0ul; iVar < nPrimVar; iVar++)
      primitivesAux[iVar] = nodes->GetPrimitive(iPoint, iVar);
    for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
      primitivesAux[rhosIndex+iSpecies] = primitivesAux[rhosIndex+iSpecies]/primitivesAux[rhoIndex];
    for (auto iVar = 0ul; iVar < nPrimVar; iVar++)
      nodes->SetPrimitiveAux(iPoint, iVar, primitivesAux[iVar] );
  }

  const auto& primitives = nodes->GetPrimitiveAux();

  ComputeGradientsGreenGauss(this, comm, commPer, *geometry, *config, primitives, 0, nPrimVarGrad, primIdx.Velocity(), gradient);
}

void CNEMONSSolver::ViscousResidual(CGeometry *geometry,
                                     CSolver **solverContainer,
                                     CNumerics **numericsContainer,
                                     CConfig *config, unsigned short iMesh,
                                     unsigned short iRKStep) {
  SU2_ZONE_SCOPED

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  CNumerics* numerics = numericsContainer[VISC_TERM];

  for (auto iEdge = 0ul; iEdge < geometry->GetnEdge(); iEdge++) {

    /*--- Points, coordinates and normal vector in edge ---*/
    const auto iPoint = geometry->edges->GetNode(iEdge, 0);
    const auto jPoint = geometry->edges->GetNode(iEdge, 1);
    numerics->SetCoord(geometry->nodes->GetCoord(iPoint),
                       geometry->nodes->GetCoord(jPoint) );
    numerics->SetNormal(geometry->edges->GetNormal(iEdge));

    /*--- Primitive variables, and gradient ---*/
    numerics->SetConservative   (nodes->GetSolution(iPoint),
                                 nodes->GetSolution(jPoint) );
    numerics->SetPrimitive      (nodes->GetPrimitive(iPoint),
                                 nodes->GetPrimitive(jPoint) );
    numerics->SetPrimVarGradient(nodes->GetGradientPrimitive(iPoint),
                                 nodes->GetGradientPrimitive(jPoint) );

    /*--- Pass supplementary information to CNumerics ---*/
    numerics->SetdPdU  (nodes->GetdPdU(iPoint),   nodes->GetdPdU(jPoint));
    numerics->SetdTdU  (nodes->GetdTdU(iPoint),   nodes->GetdTdU(jPoint));
    numerics->SetdTvedU(nodes->GetdTvedU(iPoint), nodes->GetdTvedU(jPoint));
    numerics->SetEve   (nodes->GetEve(iPoint),    nodes->GetEve(jPoint));
    numerics->SetCvve  (nodes->GetCvve(iPoint),   nodes->GetCvve(jPoint));

    /*--- Species diffusion coefficients ---*/
    numerics->SetDiffusionCoeff(nodes->GetDiffusionCoeff(iPoint),
                                nodes->GetDiffusionCoeff(jPoint) );

    /*--- Laminar viscosity ---*/
    numerics->SetLaminarViscosity(nodes->GetLaminarViscosity(iPoint),
                                  nodes->GetLaminarViscosity(jPoint) );

    /*--- Eddy viscosity ---*/
    numerics->SetEddyViscosity(nodes->GetEddyViscosity(iPoint),
                               nodes->GetEddyViscosity(jPoint) );

    /*--- Thermal conductivity ---*/
    numerics->SetThermalConductivity(nodes->GetThermalConductivity(iPoint),
                                     nodes->GetThermalConductivity(jPoint));

    /*--- Vib-el. thermal conductivity ---*/
    numerics->SetThermalConductivityVe(nodes->GetThermalConductivityVe(iPoint),
                                        nodes->GetThermalConductivityVe(jPoint) );

    /*--- Compute and update valResidual ---*/
    auto valResidual = numerics->ComputeResidual(config);

    /*--- Check for NaNs before applying the valResidual to the linear system ---*/
    bool err = CNumerics::CheckResidualNaNs(implicit, nVar, valResidual);

    /*--- Update the valResidual and Jacobian ---*/
    if (!err) {
      linSysRes.SubtractBlock(iPoint, valResidual);
      linSysRes.AddBlock(jPoint, valResidual);
      if (implicit) {
        jacobian.UpdateBlocksSub(iEdge, iPoint, jPoint, valResidual.jacobianI, valResidual.jacobianJ);
      }
    }
  } //iEdge
}

void CNEMONSSolver::BCHeatFluxNonCatalyticWall(CGeometry *geometry,
                                                 CSolver **solverContainer,
                                                 CNumerics *convNumerics,
                                                 CNumerics *sourNumerics,
                                                 CConfig *config,
                                                 unsigned short marker) {
  SU2_ZONE_SCOPED

  /*--- Local variables ---*/
  const auto markerTag = config->GetMarkerAllTagBound(marker);
  su2double wallHeatFlux = config->GetWallHeatFlux(markerTag) / config->GetHeatFluxRef();
  if (config->GetIntegratedHeatFlux()) {
    wallHeatFlux /= geometry->GetSurfaceArea(config, marker);
  }
  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);

  /*--- Set "Proportional control" coefficient ---*/
  const su2double pcontrol = 1.0;

  /*--- Get the locations of the primitive variables ---*/
  const unsigned short tIndex = nodes->GetTIndex();
  const unsigned short tveIndex = nodes->GetTveIndex();

  /*--- Loop over all of the vertices on this boundary marker ---*/
  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {

    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/
    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- Compute dual-grid area and boundary normal ---*/
    const auto normal = geometry->vertex[marker][iVertex]->GetNormal();
    const su2double area = GeometryToolbox::Norm(nDim, normal);

    /*--- Initialize the convective & viscous residuals to zero ---*/
    for (auto iVar = 0ul; iVar < nVar; iVar++) {resVisc[iVar] = 0.0;}

    /*--- Set the residual on the boundary with the specified heat flux ---*/
    // TODO: Look into this!
    // Note: Contributions from qtr and qve are used for proportional control
    //       to drive the solution toward the specified heatflux more quickly.
    const auto gradV  = nodes->GetGradientPrimitive(iPoint);
    su2double dTdn   = 0.0;
    su2double dTvedn = 0.0;
    for (auto iDim = 0ul; iDim < nDim; iDim++) {
      dTdn   += gradV[tIndex][iDim]*normal[iDim];
      dTvedn += gradV[tveIndex][iDim]*normal[iDim];
    }
    const su2double ktr = nodes->GetThermalConductivity(iPoint);
    const su2double kve = nodes->GetThermalConductivityVe(iPoint);

    /*--- Compute residual ---*/
    resVisc[nSpecies+nDim]   += pcontrol*(ktr*dTdn+kve*dTvedn) +
                                    wallHeatFlux*area;
    resVisc[nSpecies+nDim+1] += pcontrol*(kve*dTvedn) +
                                    wallHeatFlux*area;

    /*--- Impose the value of the velocity as a strong boundary
    condition (Dirichlet). Fix the velocity and remove any
    contribution to the residual at this node. ---*/
    su2double zero[MAXNDIM] = {0.0};
    nodes->SetVelocityOld(iPoint, zero);

    for (auto iDim = 0ul; iDim < nDim; iDim++)
      linSysRes(iPoint, nSpecies+iDim) = 0.0;
    nodes->SetVelResTruncErrorZero(iPoint);

    /*--- Apply viscous residual to the linear system ---*/
    linSysRes.SubtractBlock(iPoint, resVisc);

    if (implicit) {
      /*--- Enforce the no-slip boundary condition in a strong way ---*/
      for (int iVar = nSpecies; iVar < nSpecies+nDim; iVar++) {
        jacobian.DeleteValsRowi(iPoint, iVar);
      }
    }

  }
  END_SU2_OMP_FOR
}

void CNEMONSSolver::BCHeatFluxWall(CGeometry *geometry,
                                     CSolver **solverContainer,
                                     CNumerics *convNumerics,
                                     CNumerics *sourNumerics,
                                     CConfig *config,
                                     unsigned short marker) {
  SU2_ZONE_SCOPED

  bool catalytic = config->GetCatalyticWall(marker);

  if (catalytic) { BCHeatFluxCatalyticWall(geometry, solverContainer, convNumerics,
                                             sourNumerics, config, marker);

  } else { BCHeatFluxNonCatalyticWall(geometry, solverContainer, convNumerics,
                                        sourNumerics, config, marker);
  }
}

void CNEMONSSolver::BCHeatFluxCatalyticWall(CGeometry *geometry,
                                              CSolver **solverContainer,
                                              CNumerics *convNumerics,
                                              CNumerics *sourNumerics,
                                              CConfig *config,
                                              unsigned short marker) {
  SU2_ZONE_SCOPED

  SU2_MPI::Error("BC_HEATFLUX with catalytic wall: Not operational in NEMO.", CURRENT_FUNCTION);
  //TODO: SCALE WITH EDDY VISC
  /*--- Local variables ---*/
  unsigned long iPoint;
  su2double rho, ys;
  su2double *normal, area;
  su2double *ds, *dYdn, sdYdn;
  su2double **gradY;

  /*--- Assign booleans ---*/
  bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  bool catalytic = false;

  /*--- Set "Proportional control" coefficient ---*/
  su2double pcontrol = 0.6;

  /*--- Identify the boundary by string name ---*/
  string markerTag = config->GetMarkerAllTagBound(marker);

  /*--- Get the specified wall heat flux from config ---*/
  su2double wallHeatFlux = config->GetWallHeatFlux(markerTag) / config->GetHeatFluxRef();
  if (config->GetIntegratedHeatFlux()) {
    wallHeatFlux /= geometry->GetSurfaceArea(config, marker);
  }

  /*--- Get the locations of the primitive variables ---*/
  const unsigned short tIndex    = nodes->GetTIndex();
  const unsigned short tveIndex  = nodes->GetTveIndex();
  const unsigned short rhosIndex = nodes->GetRhosIndex();
  const unsigned short rhoIndex  = nodes->GetRhoIndex();

  /*--- Allocate arrays ---*/
  dYdn = new su2double[nSpecies];
  gradY = new su2double*[nSpecies];
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
    gradY[iSpecies] = new su2double[nDim];

  /*--- Loop over all of the vertices on this boundary marker ---*/
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
    iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/
    if (geometry->nodes->GetDomain(iPoint)) {

      /*--- Compute dual-grid area and boundary normal ---*/
      normal = geometry->vertex[marker][iVertex]->GetNormal();
      area = GeometryToolbox::Norm(nDim, normal);

      /*--- Initialize the convective & viscous residuals to zero ---*/
      for (auto iVar = 0ul; iVar < nVar; iVar++) {
        resVisc[iVar] = 0.0;
        resSour[iVar] = 0.0;
      }

      /*--- Assign wall velocity to "Vector" array ---*/
      for (auto iDim = 0ul; iDim < nDim; iDim++) auxVector[iDim] = 0.0;

      /*--- Set the residual, truncation error, and velocity value ---*/
      nodes->SetVelocityOld(iPoint,auxVector);
      for (auto iDim = 0ul; iDim < nDim; iDim++) {
        linSysRes(iPoint, nSpecies+iDim) = 0.0;
        nodes->SetValResTruncErrorZero(iPoint,nSpecies+iDim);
      }

      /*--- Get temperature gradient information ---*/
      const auto v = nodes->GetPrimitive(iPoint);
      const auto gradV  = nodes->GetGradientPrimitive(iPoint);
      su2double dTdn   = 0.0;
      su2double dTvedn = 0.0;
      for (auto iDim = 0ul; iDim < nDim; iDim++) {
        dTdn   += gradV[tIndex][iDim]*normal[iDim];
        dTvedn += gradV[tveIndex][iDim]*normal[iDim];
      }

      if (catalytic) {
        SU2_MPI::Error("NEED TO IMPLEMENT CATALYTIC BOUNDARIES IN HEATFLUX!!!",CURRENT_FUNCTION);
      }
      else {

        /*--- Rename for convenience ---*/
        rho = v[rhoIndex];
        ds  = nodes->GetDiffusionCoeff(iPoint);

        /*--- Calculate normal derivative of mass fraction ---*/
        for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
          ys = v[rhosIndex+iSpecies]/rho;
          dYdn[iSpecies] = 0.0;
          for (auto iDim = 0ul; iDim < nDim; iDim++)
            dYdn[iSpecies] += 1.0/rho * (gradV[rhosIndex+iSpecies][iDim] -
                ys*gradV[rhoIndex][iDim])*normal[iDim];
        }

        /*--- Calculate supplementary quantities ---*/
        sdYdn = 0.0;
        for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
          sdYdn += rho*ds[iSpecies]*dYdn[iSpecies];

        for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
          ys   = v[rhosIndex+iSpecies]/rho;
          //eves = nodes->CalcEve(config, v[tveIndex], iSpecies);
          //hs   = nodes->CalcHs(config, v[tIndex], eves, iSpecies);
          //          Res_Visc[iSpecies] = -rho*ds[iSpecies]*dYdn[iSpecies] + ys*sdYdn;
          //          Res_Visc[nSpecies+nDim]   += Res_Visc[iSpecies]*hs;
          //          Res_Visc[nSpecies+nDim+1] += Res_Visc[iSpecies]*eves;
        }
      }

      /*--- Get node thermal conductivity ---*/
      su2double ktr = nodes->GetThermalConductivity(iPoint);
      su2double kve = nodes->GetThermalConductivityVe(iPoint);

      /*--- Set the residual on the boundary with the specified heat flux ---*/
      // Note: Contributions from qtr and qve are used for proportional control
      //       to drive the solution toward the specified heatflux more quickly.
      resVisc[nSpecies+nDim]   += pcontrol*(ktr*dTdn+kve*dTvedn) +
          wallHeatFlux*area;
      resVisc[nSpecies+nDim+1] += pcontrol*(kve*dTvedn) +
          wallHeatFlux*area;

      /*--- Viscous contribution to the residual at the wall ---*/
      linSysRes.SubtractBlock(iPoint, resVisc);

      //      /*--- Apply the non-catalytic wall boundary ---*/
      //      // Note: We are re-calculating the chemistry residual and adding it to
      //      //       the linear system to eliminate the contribution from the solution
      //      //       (convention is to subtract sources)
      //      sourNumerics->SetConservative(nodes->GetSolution(),
      //                                     nodes->GetSolution() );
      //      sourNumerics->SetPrimitive   (nodes->GetPrimVar() ,
      //                                     nodes->GetPrimVar()  );
      //      sourNumerics->SetdPdU        (nodes->GetdPdU()    ,
      //                                     nodes->GetdPdU()     );
      //      sourNumerics->SetdTdU        (nodes->GetdTdU()    ,
      //                                     nodes->GetdTdU()     );
      //      sourNumerics->SetdTvedU      (nodes->GetdTvedU()  ,
      //                                     nodes->GetdTvedU()   );
      //      sourNumerics->SetVolume      (geometry->nodes->GetVolume());
      //      sourNumerics->ComputeChemistry(Res_Sour, Jacobian_i, config);
      //      LinSysRes.AddBlock(iPoint, Res_Sour);
      //      if (implicit)
      //        Jacobian.AddBlock2Diag(iPoint, iPoint, Jacobian_i);

      /*--- Only change velocity-rows of the Jacobian (includes 1 in the diagonal)/
       Note that we need to add a contribution for moving walls to the Jacobian. ---*/
      if (implicit) {
        /*--- Enforce the no-slip boundary condition in a strong way ---*/
        for (auto iVar = nSpecies; iVar < nSpecies+nDim; iVar++) {
          jacobian.DeleteValsRowi(iPoint, iVar);
        }
      }

    }
  }

  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
    delete [] gradY[iSpecies];
  delete [] gradY;
  delete [] dYdn;
}

void CNEMONSSolver::BCIsothermalWall(CGeometry *geometry, CSolver **solverContainer,
                                       CNumerics *convNumerics, CNumerics *sourNumerics,
                                       CConfig *config, unsigned short marker) {
  SU2_ZONE_SCOPED

  bool catalytic = config->GetCatalyticWall(marker);

  if (catalytic) { BCIsothermalCatalyticWall(geometry, solverContainer, convNumerics,
                                             sourNumerics, config, marker);

  } else { BCIsothermalNonCatalyticWall(geometry, solverContainer, convNumerics,
                                          sourNumerics, config, marker);
  }
}

void CNEMONSSolver::BCIsothermalNonCatalyticWall(CGeometry *geometry,
                                                   CSolver **solverContainer,
                                                   CNumerics *convNumerics,
                                                   CNumerics *sourNumerics,
                                                   CConfig *config,
                                                   unsigned short marker) {
  SU2_ZONE_SCOPED

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const bool ionization = config->GetIonization();
  su2double unitNormal[MAXNDIM] = {0.0};

  if (ionization) {
    SU2_MPI::Error("NEED TO TAKE A CLOSER LOOK AT THE JACOBIAN W/ IONIZATION",CURRENT_FUNCTION);
  }

  /*--- Define 'proportional control' constant ---*/
  const su2double c = 5;

  /*--- Identify the boundary ---*/
  const auto markerTag = config->GetMarkerAllTagBound(marker);

  /*--- Retrieve the specified wall temperature ---*/
  const su2double twall = config->GetIsothermalTemperature(markerTag);

  su2double **valJacobianI = nullptr;
  if (implicit) {
    valJacobianI = new su2double* [nVar];
    for (auto iVar = 0ul; iVar < nVar; iVar++)
      valJacobianI[iVar] = new su2double [nVar] ();
  }

  /*--- Loop over boundary points to calculate energy flux ---*/
  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {

    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- Compute dual-grid area and boundary normal ---*/
    const auto normal = geometry->vertex[marker][iVertex]->GetNormal();
    const su2double area = GeometryToolbox::Norm(nDim, normal);
    for (auto iDim = 0ul; iDim < nDim; iDim++)
      unitNormal[iDim] = normal[iDim]/area;

    /*--- Compute closest normal neighbor ---*/
    const auto pointNormal = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

    /*--- Compute distance between wall & normal neighbor ---*/
    const auto coordI = geometry->nodes->GetCoord(iPoint);
    const auto coordJ = geometry->nodes->GetCoord(pointNormal);

    const su2double distIj = GeometryToolbox::Distance(nDim, coordI, coordJ);

    /*--- Store the corrected velocity at the wall which will
     be zero (v = 0), unless there is grid motion (v = u_wall)---*/
    su2double zero[MAXNDIM] = {0.0};
    nodes->SetVelocityOld(iPoint, zero);

    /*--- Initialize viscous residual to zero ---*/
    for (auto iVar = 0ul; iVar < nVar; iVar ++) {resVisc[iVar] = 0.0;}

    for (auto iDim = 0ul; iDim < nDim; iDim++)
      linSysRes(iPoint, nSpecies+iDim) = 0.0;
    nodes->SetVelResTruncErrorZero(iPoint);

    /*--- Calculate the gradient of temperature ---*/
    const su2double ti   = nodes->GetTemperature(iPoint);
    const su2double tj   = nodes->GetTemperature(pointNormal);
    const su2double tvei = nodes->GetTemperatureVe(iPoint);
    const su2double tvej = nodes->GetTemperatureVe(pointNormal);

    /*--- Rename variables for convenience ---*/
    const su2double ktr = nodes->GetThermalConductivity(iPoint);
    const su2double kve = nodes->GetThermalConductivityVe(iPoint);

    /*--- Apply to the linear system ---*/
    resVisc[nSpecies+nDim]   = ((ktr*(ti-tj)    + kve*(tvei-tvej)) +
                                 (ktr*(twall-ti) + kve*(twall-tvei))*c)*area/distIj;
    resVisc[nSpecies+nDim+1] = (kve*(tvei-tvej) + kve*(twall-tvei) *c)*area/distIj;

    /*--- Calculate Jacobian for implicit time stepping ---*/
    if (implicit) {

      /*--- Initialize Jacobian to zero ---*/
      for (auto iVar = 0ul; iVar < nVar; iVar++)
        for (auto jVar = 0ul; jVar < nVar; jVar++)
          valJacobianI[iVar][jVar] = 0.0;

      /*--- Add contributions to the Jacobian from the weak enforcement of the energy equations. ---*/
      const auto dTdU   = nodes->GetdTdU(iPoint);
      const auto dTvedU = nodes->GetdTvedU(iPoint);
      const su2double theta = GeometryToolbox::SquaredNorm(nDim, unitNormal);

      for (auto iVar = 0ul; iVar < nVar; iVar++) {
        valJacobianI[nSpecies+nDim][iVar]   = -(ktr*theta/distIj*dTdU[iVar] +
                                              kve*theta/distIj*dTvedU[iVar])*area;
        valJacobianI[nSpecies+nDim+1][iVar] = - kve*theta/distIj*dTvedU[iVar]*area;
      }
    } // implicit

    /*--- Convective and viscous contributions to the residual at the wall ---*/
    linSysRes.SubtractBlock(iPoint, resVisc);

    /*--- Enforce the no-slip boundary condition in a strong way by
     modifying the velocity-rows of the Jacobian (1 on the diagonal).
     And add the contributions to the Jacobian due to energy. ---*/
    if (implicit) {
      jacobian.SubtractBlock2Diag(iPoint, valJacobianI);

      for (auto iVar = 1u; iVar <= nDim; iVar++) {
        jacobian.DeleteValsRowi(iPoint, iVar);
      }
    }
  }
  END_SU2_OMP_FOR

  if (valJacobianI)
    for (auto iVar = 0ul; iVar < nVar; iVar++)
      delete [] valJacobianI[iVar];
  delete [] valJacobianI;

}

void CNEMONSSolver::BCIsothermalCatalyticWall(CGeometry *geometry,
                                                CSolver **solverContainer,
                                                CNumerics *convNumerics,
                                                CNumerics *sourNumerics,
                                                CConfig *config,
                                                unsigned short marker) {
  SU2_ZONE_SCOPED

  /*--- Call standard isothermal BC to apply no-slip and energy b.c.'s ---*/
  BCIsothermalNonCatalyticWall(geometry, solverContainer, convNumerics,
                                 sourNumerics, config, marker);

  /*--- Local variables ---*/
  su2double **gradY, **dVdU;

  /*--- Assign booleans ---*/
  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const bool supercatalyticWall = config->GetSupercatalyticWall();

  /*--- Get universal information ---*/
  const su2double ruSI = UNIVERSAL_GAS_CONSTANT;
  const su2double ru = 1000.0*ruSI;
  const auto& ms = fluidModel->GetSpeciesMolarMass();

  /*--- Get the locations of the primitive variables ---*/
  const unsigned short rhosIndex  = nodes->GetRhosIndex();
  const unsigned short rhoIndex   = nodes->GetRhoIndex();
  const unsigned short tIndex     = nodes->GetTIndex();
  const unsigned short tveIndex   = nodes->GetTveIndex();

  /*--- Allocate arrays ---*/
  gradY = new su2double*[nSpecies];
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
    gradY[iSpecies] = new su2double[nDim];
  dVdU = new su2double*[nVar];
  for (auto iVar = 0ul; iVar < nVar; iVar++)
    dVdU[iVar] = new su2double[nVar];

  /*--- Loop over all of the vertices on this boundary marker ---*/
  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {

    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/
    if (geometry->nodes->GetDomain(iPoint)) {

      /*--- Compute closest normal neighbor ---*/
      const auto jPoint = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

      /*--- Compute distance between wall & normal neighbor ---*/
      const auto coordI = geometry->nodes->GetCoord(iPoint);
      const auto coordJ = geometry->nodes->GetCoord(jPoint);
      const su2double dij = GeometryToolbox::Distance(nDim, coordI, coordJ);

      /*--- Compute dual-grid area and boundary normal ---*/
      const auto normal = geometry->vertex[marker][iVertex]->GetNormal();
      const su2double area = GeometryToolbox::Norm(nDim, normal);

      /*--- Initialize the viscous residual to zero ---*/
      for (auto iVar = 0ul; iVar < nVar; iVar++) resVisc[iVar] = 0.0;

      /*--- Get primitive information ---*/
      const auto& vi = nodes->GetPrimitive(iPoint);
      const auto& vj = nodes->GetPrimitive(jPoint);
      const auto& di = nodes->GetDiffusionCoeff(iPoint);
      const auto& eves = nodes->GetEve(iPoint);
      const auto& hs = fluidModel->ComputeSpeciesEnthalpy(vi[tIndex], vi[tveIndex], eves);
      const su2double rho = vi[rhoIndex];
      const auto& dTdU = nodes->GetdTdU(iPoint);
      const auto& dTvedU = nodes->GetdTvedU(iPoint);

      if (supercatalyticWall) {

        const auto& yst = config->GetSupercatalyticWallComposition();

        /*--- Calculate supplementary quantities ---*/
        su2double dYdn = 0.0, sdYdn = 0.0;
        for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
          dYdn = (yst[iSpecies]-vj[rhosIndex+iSpecies]/vj[rhoIndex])/dij;
          sdYdn += rho*di[iSpecies]*dYdn;
        }

        /*--- Calculate species residual at wall ---*/
        for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
          dYdn = (yst[iSpecies]-vj[rhosIndex+iSpecies]/vj[rhoIndex])/dij;
          resVisc[iSpecies]  = -(-rho*di[iSpecies]*dYdn+yst[iSpecies]*sdYdn)*area;
        }

        if (implicit) {
          /*--- Initialize the transformation matrix ---*/
          for (auto iVar = 0ul; iVar < nVar; iVar++)
            for (auto jVar = 0ul; jVar < nVar; jVar++) {
              dVdU[iVar][jVar] = 0.0;
              jacobianJ[iVar][jVar] = 0.0;
              jacobianI[iVar][jVar] = 0.0;
            }

          /*--- Populate transformation matrix ---*/
          // dYsdrk
          for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
            for (auto jSpecies = 0ul; jSpecies < nSpecies; jSpecies++)
              dVdU[iSpecies][jSpecies] += -1.0/rho*yst[iSpecies];
            dVdU[iSpecies][iSpecies] += 1.0/rho;
          }
          for (auto iVar = 0ul; iVar < nVar; iVar++) {
            dVdU[nSpecies+nDim][iVar]   = dTdU[iVar];
            dVdU[nSpecies+nDim+1][iVar] = dTvedU[iVar];
          }

          /*--- Calculate supplementary quantities ---*/
          const auto& cvtrs = fluidModel->GetSpeciesCvTraRot();
          const auto& cvve = nodes->GetCvve(iPoint);

          /*--- Take the primitive var. Jacobian & store in Jac. jj ---*/
          // Species mass fraction
          for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
            for (auto jSpecies = 0ul; jSpecies < nSpecies; jSpecies++)
              jacobianJ[iSpecies][jSpecies] += -yst[iSpecies]*rho*di[jSpecies]/dij;
            jacobianJ[iSpecies][iSpecies] += rho*di[iSpecies]/dij - sdYdn;
          }

          // Temperature
          for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
            for (auto jSpecies = 0ul; jSpecies < nSpecies; jSpecies++) {
              jacobianJ[nSpecies+nDim][iSpecies] += jacobianJ[jSpecies][iSpecies]*hs[iSpecies];
            }
            jacobianJ[nSpecies+nDim][nSpecies+nDim] += resVisc[iSpecies]/area*(ru/ms[iSpecies] +
                                                                                 cvtrs[iSpecies]  );
            jacobianJ[nSpecies+nDim][nSpecies+nDim+1] += resVisc[iSpecies]/area*cvve[iSpecies];
          }

          // Vib.-El. Temperature
          for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
            for (auto jSpecies = 0ul; jSpecies < nSpecies; jSpecies++)
              jacobianJ[nSpecies+nDim+1][iSpecies] += jacobianJ[jSpecies][iSpecies]*eves[iSpecies];
            jacobianJ[nSpecies+nDim+1][nSpecies+nDim+1] += resVisc[iSpecies]/area*cvve[iSpecies];
          }

          /*--- Multiply by the transformation matrix and store in Jac. ii ---*/
          for (auto iVar = 0ul; iVar < nVar; iVar++)
            for (auto jVar = 0ul; jVar < nVar; jVar++)
              for (auto kVar = 0ul; kVar < nVar; kVar++)
                jacobianI[iVar][jVar] += jacobianJ[iVar][kVar]*dVdU[kVar][jVar]*area;

          /*--- Apply to the linear system ---*/
          jacobian.SubtractBlock2Diag(iPoint, jacobianI);
        }

      } else {

        if (implicit) {
          SU2_MPI::Error("Implicit not currently available for partially catalytic wall.",CURRENT_FUNCTION);
        }

        /*--- Identify the boundary ---*/
        string markerTag = config->GetMarkerAllTagBound(marker);

        /*--- Get isothermal wall temp ----*/
        const su2double tw = config->GetIsothermalTemperature(markerTag);

        /*--- Get wall catalytic efficiency ----*/
        const su2double gam = config->GetCatalyticEfficiency();

        /*--- Get cataltyic reaction map ---*/
        const auto& rxnTable = fluidModel->GetCatalyticRecombination();

        /*--- Common catalytic flux factor ---*/
        const su2double factor = gam*rho*sqrt(ruSI*tw/2/PI_NUMBER)*area;

        /*--- Compute catalytic recombination flux ---*/
        // Ref: 10.2514/6.2022-1636
        // ws = gam_s*Ys*rho_wall*sqrt(ru*tw/(2*Pi*M_combine)*area
        for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
          int index = SU2_TYPE::Int(rxnTable(iSpecies,1));
          resVisc[iSpecies] = rxnTable(iSpecies,0)*factor*vi[index]/vi[rhoIndex]*sqrt(1/ms[index]);
        }
      }

      for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
        resVisc[nSpecies+nDim]   += (resVisc[iSpecies]*hs[iSpecies])*area;
        resVisc[nSpecies+nDim+1] += (resVisc[iSpecies]*eves[iSpecies])*area;
      }

      /*--- Viscous contribution to the residual at the wall ---*/
      linSysRes.SubtractBlock(iPoint, resVisc);
    }
  }

  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
    delete [] gradY[iSpecies];
  delete [] gradY;
  for (auto iVar = 0ul; iVar < nVar; iVar++)
    delete [] dVdU[iVar];
  delete [] dVdU;
}

void CNEMONSSolver::BCSmoluchowskiMaxwell(CGeometry *geometry,
                                            CSolver **solverContainer,
                                            CNumerics *convNumerics,
                                            CNumerics *viscNumerics,
                                            CConfig *config,
                                            unsigned short marker) {
  SU2_ZONE_SCOPED


  const bool ionization = config->GetIonization();

  if (ionization) {
    SU2_MPI::Error("NEED TO TAKE A CLOSER LOOK AT THE JACOBIAN W/ IONIZATION", CURRENT_FUNCTION);
  }

  /*--- Define 'proportional control' constant ---*/
  const su2double c = 1;

  /*---Define under-relaxation factors --- */
  const su2double alphaV = 0.1;
  const su2double alphaT = 1.0;

  /*--- Identify the boundary ---*/
  string markerTag = config->GetMarkerAllTagBound(marker);

  /*--- Retrieve the specified wall temperature and accomodation coefficients---*/
  const su2double twall = config->GetIsothermalTemperature(markerTag);
  const su2double tmac  = 1.0;
  const su2double tac   = 1.0;

  /*--- Extract necessary indices ---*/
  const unsigned short tIndex   = nodes->GetTIndex();
  const unsigned short velIndex = nodes->GetVelIndex();
  const unsigned short tveIndex = nodes->GetTveIndex();

  /*--- Loop over boundary points to calculate energy flux ---*/
  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for(auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {

    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- Compute dual-grid area and boundary normal ---*/
    const auto normal = geometry->vertex[marker][iVertex]->GetNormal();
    const su2double area = GeometryToolbox::Norm(nDim, normal);

    su2double unitNormal[MAXNDIM] = {0.0};
    for (auto iDim = 0ul; iDim < nDim; iDim++)
      unitNormal[iDim] = normal[iDim]/area;

    /*--- Compute closest normal neighbor ---*/
    const auto jPoint = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

    /*--- Compute distance between wall & normal neighbor ---*/
    const auto coordI = geometry->nodes->GetCoord(iPoint);
    const auto coordJ = geometry->nodes->GetCoord(jPoint);

    const su2double dij = GeometryToolbox::Distance(nDim, coordI, coordJ);

    /*--- Calculate Pressure ---*/
    const su2double pi   = nodes->GetPressure(iPoint);

    /*--- Calculate the gradient of temperature ---*/
    const su2double ti   = nodes->GetTemperature(iPoint);
    const su2double tj   = nodes->GetTemperature(jPoint);
    const su2double tvei = nodes->GetTemperatureVe(iPoint);
    const su2double tvej = nodes->GetTemperatureVe(jPoint);

    /*--- Rename variables for convenience ---*/
    const su2double ktr  = nodes->GetThermalConductivity(iPoint);
    const su2double kve  = nodes->GetThermalConductivityVe(iPoint);

    /*--- Retrieve Cv*density ---*/
    const su2double rhoCvtr = nodes->GetRhoCvTr(iPoint);
    const su2double rhoCvve = nodes->GetRhoCvVe(iPoint);

    /*--- Retrieve Flow Data ---*/
    const  su2double viscosity = nodes->GetLaminarViscosity(iPoint);
    const su2double density   = nodes->GetDensity(iPoint);
    const su2double valGamma     = nodes->GetGamma(iPoint);

    /*--- Retrieve Primitive Gradients ---*/
    const auto gradPrimVar = nodes->GetGradientPrimitive(iPoint);

    /*--- Calculate specific gas constant --- */
    const su2double gasConstant = fluidModel->ComputeGasConstant();

    /*--- Calculate temperature gradients normal to surface---*/ //Doubt about minus sign
    const su2double dTn = GeometryToolbox::DotProduct(nDim, gradPrimVar[tIndex], unitNormal);
    const su2double dTven = GeometryToolbox::DotProduct(nDim, gradPrimVar[tveIndex], unitNormal);

    /*--- Calculate molecular mean free path ---*/
    const su2double lambda = viscosity/density*sqrt(PI_NUMBER/(2.0*gasConstant*ti));

    /*--- Calculate Temperature Slip ---*/
    su2double tslip = ((2.0-tac)/tac)*2.0*valGamma/(valGamma+1.0)/prandtlLam*lambda*dTn+twall;

    su2double tslipVe = twall;
    if (dTven !=0) tslipVe = (tslip-twall)*(kve*rhoCvtr/dTn)/(ktr*rhoCvve/dTven)+twall;

    /*--- Calculate temperature gradients tangent to surface ---*/
    su2double vectorTangentDT[MAXNDIM] = {0.0}, vectorTangentDTve[MAXNDIM] = {0.0};
    for (auto iDim = 0ul; iDim < nDim; iDim++) {
      vectorTangentDT[iDim]   = gradPrimVar[tIndex][iDim] - dTn * unitNormal[iDim];
      vectorTangentDTve[iDim] = gradPrimVar[tveIndex][iDim] - dTven * unitNormal[iDim];
    }

    /*--- Calculate Heatflux tangent to surface ---*/
    su2double vectorTangentHF[MAXNDIM] = {0.0};
    for (auto iDim = 0ul; iDim < nDim; iDim++)
      vectorTangentHF[iDim] = -ktr*vectorTangentDT[iDim]-kve*vectorTangentDTve[iDim];

    /*--- Initialize viscous residual to zero ---*/
    for (auto iVar = 0ul; iVar < nVar; iVar ++) resVisc[iVar] = 0.0;

    /*--- Compute wall shear stress (using the stress tensor) ---*/
    su2double tau[MAXNDIM][MAXNDIM] = {{0.0}};
    CNumerics::ComputeStressTensor(nDim, tau, gradPrimVar+velIndex, viscosity);

    su2double tauTangent[MAXNDIM] = {0.0};
    GeometryToolbox::TangentProjection(nDim,tau,unitNormal,tauTangent);

    /*--- Store the Slip Velocity at the wall */
    for (auto iDim = 0ul; iDim < nDim; iDim++)
      auxVector[iDim] = lambda/viscosity*(2.0-tmac)/tmac*(tauTangent[iDim])-3.0/4.0*(valGamma-1.0)/valGamma*prandtlLam/pi*vectorTangentHF[iDim];

    /*--- Apply under-relaxation ---*/
    tslip    = (1.0-alphaT)*nodes->GetTemperature(iPoint)+(alphaT)*tslip;
    tslipVe = (1.0-alphaT)*nodes->GetTemperatureVe(iPoint)+(alphaT)*tslipVe;

    for (auto iDim = 0ul; iDim < nDim; iDim++){
      auxVector[iDim] = (1.0-alphaV)*nodes->GetVelocity(iPoint,iDim)+(alphaV)*auxVector[iDim];
    }

    nodes->SetVelocityOld(iPoint,auxVector);

    for (auto iDim = 0ul; iDim < nDim; iDim++) {
      linSysRes(iPoint, nSpecies+iDim) = 0.0;
      nodes->SetValResTruncErrorZero(iPoint,nSpecies+iDim);
    }

    /*--- Apply to the linear system ---*/
    resVisc[nSpecies+nDim]   = ((ktr*(ti-tj)    + kve*(tvei-tvej)) +
                                 (ktr*(tslip-ti) + kve*(tslipVe-tvei))*c)*area/dij;
    resVisc[nSpecies+nDim+1] = (kve*(tvei-tvej) + kve*(tslipVe-tvei)*c)*area/dij;

    linSysRes.SubtractBlock(iPoint, resVisc);
  }
  END_SU2_OMP_FOR
}

void CNEMONSSolver::SetTauWallWF(CGeometry *geometry, CSolver **solverContainer, const CConfig *config) {
  SU2_ZONE_SCOPED
    SU2_MPI::Error("Wall Functions not yet operational in NEMO.", CURRENT_FUNCTION);
}

