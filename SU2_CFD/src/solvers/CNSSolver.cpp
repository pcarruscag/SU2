/*!
 * \file CNSSolver.cpp
 * \brief Main subroutines for solving Finite-Volume Navier-Stokes flow problems.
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

#include "../../include/solvers/CNSSolver.hpp"
#include "../../include/variables/CNSVariable.hpp"
#include "../../../Common/include/toolboxes/printing_toolbox.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../include/solvers/CFVMFlowSolverBase.inl"

/*--- Explicit instantiation of the parent class of CEulerSolver,
 *    to spread the compilation over two cpp files. ---*/
template class CFVMFlowSolverBase<CEulerVariable, EnumRegime::COMPRESSIBLE>;


CNSSolver::CNSSolver(CGeometry *geometry, CConfig *config, unsigned short iMesh) :
           CEulerSolver(geometry, config, iMesh, true) {
  SU2_ZONE_SCOPED

  /*--- This constructor only allocates/inits what is extra to CEulerSolver. ---*/

  /*--- Buffet sensor in all the markers and coefficients ---*/

  buffetSensor.resize(nMarker);
  for (unsigned long i = 0; i< nMarker; ++i) buffetSensor[i].resize(nVertex[i], 0.0);
  buffetMetric.resize(nMarker, 0.0);
  surfaceBuffetMetric.resize(config->GetnMarkerMonitoring(), 0.0);

  /*--- Read farfield conditions from config ---*/

  viscosityInf   = config->GetViscosityFreeStreamND();
  prandtlTurb    = config->GetPrandtlTurb();
  tkeInf         = config->GetTkeFreeStreamND();

  /*--- Initialize the seed values for forward mode differentiation. ---*/

  switch(config->GetDirectDiff()) {
    case D_VISCOSITY:
      SU2_TYPE::SetDerivative(viscosityInf, 1.0);
      break;
    default:
      /*--- Already done upstream. ---*/
      break;
  }

}

void CNSSolver::Preprocessing(CGeometry *geometry, CSolver **solverContainer, CConfig *config, unsigned short iMesh,
                              unsigned short iRKStep, unsigned short runTimeEqSystem, bool output) {
  SU2_ZONE_SCOPED

  const auto innerIter = config->GetInnerIter();
  const bool muscl = config->GetMUSCLFlow() && (iMesh == MESH_0);
  const bool center = (config->GetKindConvNumSchemeFlow() == SPACE_CENTERED);
  const bool limiter = (config->GetKindSlopeLimitFlow() != LIMITER::NONE) && (innerIter <= config->GetLimiterIter());
  const bool vanAlbada = (config->GetKindSlopeLimitFlow() == LIMITER::VAN_ALBADA_EDGE);
  const bool wallFunctions = config->GetWallFunctions();

  /*--- Common preprocessing steps (implemented by CEulerSolver) ---*/

  CommonPreprocessing(geometry, solverContainer, config, iMesh, iRKStep, runTimeEqSystem, output);

  /*--- Compute gradient for MUSCL reconstruction, for output (i.e. the
   turbulence solver, and post) only temperature and velocity are needed ---*/

  const auto nPrimVarGradBak = nPrimVarGrad;
  if (output) OmpMasterAssignBarrier(nPrimVarGrad, 1+nDim);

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

  if (output) OmpMasterAssignBarrier(nPrimVarGrad, nPrimVarGradBak);

  /*--- Compute the limiters ---*/

  if (muscl && !center && limiter && !vanAlbada && !output) {
    SetPrimitiveLimiter(geometry, config);
  }

  if (output || config->GetVorticityConfinement()) {
    ComputeVorticityAndStrainMag(*config, geometry, iMesh);
  }

  /*--- Compute the TauWall from the wall functions ---*/

  if (wallFunctions) {
    SetTauWallWF(geometry, solverContainer, config);
  }

}

unsigned long CNSSolver::SetPrimitiveVariables(CSolver **solverContainer, const CConfig *config) {
  SU2_ZONE_SCOPED

  /*--- Number of non-physical points, local to the thread, needs
   *    further reduction if function is called in parallel ---*/
  unsigned long nonPhysicalPoints = 0;

  const TurbModel turbModel = config->GetKindTurbModel();
  const bool tkeNeeded = (turbModel == TurbModel::SST);

  AD::StartNoSharedReading();

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint ++) {

    /*--- Retrieve the value of the kinetic energy (if needed). ---*/

    su2double eddyVisc = 0.0, turbKe = 0.0;

    if (turbModel != TurbModel::NONE && solverContainer[TURB_SOL] != nullptr) {
      eddyVisc = solverContainer[TURB_SOL]->GetNodes()->GetmuT(iPoint);
      if (tkeNeeded) turbKe = solverContainer[TURB_SOL]->GetNodes()->GetSolution(iPoint,0);

      if (config->GetKindHybridRANSLES() != NO_HYBRIDRANSLES) {
        su2double desLengthScale = solverContainer[TURB_SOL]->GetNodes()->GetDESLengthScale(iPoint);
        nodes->SetDESLengthScale(iPoint, desLengthScale);
        su2double lesMode = solverContainer[TURB_SOL]->GetNodes()->GetLESMode(iPoint);
        nodes->SetLESMode(iPoint, lesMode);
      }
    }

    /*--- Compressible flow, primitive variables nDim+5, (T, vx, vy, vz, P, rho, h, c, lamMu, eddyMu, ThCond, Cp) ---*/

    auto* nsNodes = static_cast<CNSVariable*>(nodes);
    bool physical = nsNodes->SetPrimVar(iPoint, eddyVisc, turbKe, GetFluidModel());
    nsNodes->SetSecondaryVar(iPoint, GetFluidModel());

    /*--- Check for non-realizable states for reporting. ---*/

    nonPhysicalPoints += !physical;

  }
  END_SU2_OMP_FOR

  AD::EndNoSharedReading();

  return nonPhysicalPoints;
}

CNumerics::ResidualType<> CNSSolver::Viscous_Residual(unsigned long iEdge, CGeometry *geometry,
                                                      CSolver **solverContainer, CNumerics *numerics,
                                                      CConfig *config) {
  return ViscousResidualImpl(iEdge, geometry, solverContainer, numerics, config);
}

void CNSSolver::BuffetMonitoring(const CGeometry *geometry, const CConfig *config) {
  SU2_ZONE_SCOPED

  unsigned long iVertex, iMarker;
  unsigned short iMarkerMonitoring;
  const su2double* velFS = velocityInf;
  const su2double k = config->GetBuffetK(), lam = config->GetBuffetLambda(), sref = config->GetRefArea();

  const su2double velMagFS = GeometryToolbox::Norm(nDim, velFS);

  /*-- Variables initialization ---*/

  totalBuffetMetric = 0.0;

  for (iMarkerMonitoring = 0; iMarkerMonitoring < config->GetnMarkerMonitoring(); iMarkerMonitoring++) {
    surfaceBuffetMetric[iMarkerMonitoring] = 0.0;
  }

  /*--- Loop over the Euler and Navier-Stokes markers ---*/

  for (iMarker = 0; iMarker < nMarker; iMarker++) {

    buffetMetric[iMarker] = 0.0;

    const auto monitoring = config->GetMarkerAllMonitoring(iMarker);

    if (config->GetViscousWall(iMarker)) {

      /*--- Loop over the vertices to compute the buffet sensor ---*/

      for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {

        /*--- Perform dot product of skin friction with freestream velocity ---*/

        const su2double skinFrictionMag = GeometryToolbox::Norm(nDim, cSkinFriction[iMarker][iVertex]);
        su2double skinFrictionDot = GeometryToolbox::DotProduct(nDim, cSkinFriction[iMarker][iVertex], velFS);

        /*--- Normalize the dot product ---*/

        skinFrictionDot /= skinFrictionMag*velMagFS;

        /*--- Compute Heaviside function ---*/

        buffetSensor[iMarker][iVertex] = 1./(1. + exp(2.*k*(skinFrictionDot + lam)));

        /*--- Integrate buffet sensor ---*/

        if (monitoring == YES){

          auto normal = geometry->vertex[iMarker][iVertex]->GetNormal();
          su2double area = GeometryToolbox::Norm(nDim, normal);

          buffetMetric[iMarker] += buffetSensor[iMarker][iVertex]*area/sref;

        }

      }

      if (monitoring == YES){

        totalBuffetMetric += buffetMetric[iMarker];

        /*--- Per surface buffet metric ---*/

        for (iMarkerMonitoring = 0; iMarkerMonitoring < config->GetnMarkerMonitoring(); iMarkerMonitoring++) {
          auto monitoringTag = config->GetMarkerMonitoringTagBound(iMarkerMonitoring);
          auto markerTag = config->GetMarkerAllTagBound(iMarker);
          if (markerTag == monitoringTag)
            surfaceBuffetMetric[iMarkerMonitoring] = buffetMetric[iMarker];
        }

      }

    }

  }

  /*--- Add buffet metric information using all the nodes ---*/

  su2double myTotalBuffetMetric = totalBuffetMetric;
  SU2_MPI::Allreduce(&myTotalBuffetMetric, &totalBuffetMetric, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

  /*--- Add the buffet metric on the surfaces using all the nodes ---*/

  auto localCopy = surfaceBuffetMetric;
  SU2_MPI::Allreduce(localCopy.data(), surfaceBuffetMetric.data(), localCopy.size(), MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

}

void CNSSolver::EvaluateObjFunc(const CConfig *config, CSolver**) {
  SU2_ZONE_SCOPED

  unsigned short iMarkerMonitoring, kindObjFunc;
  su2double weightObjFunc;

  /*--- Evaluate objective functions common to Euler and NS solvers ---*/

  CEulerSolver::EvaluateObjFunc(config, nullptr);

  /*--- Evaluate objective functions specific to NS solver ---*/

  for (iMarkerMonitoring = 0; iMarkerMonitoring < config->GetnMarkerMonitoring(); iMarkerMonitoring++) {

    weightObjFunc = config->GetWeightObjFunc(iMarkerMonitoring);
    kindObjFunc = config->GetKindObjFunc(iMarkerMonitoring);

    switch(kindObjFunc) {
      case BUFFET_SENSOR:
          totalComboObj +=weightObjFunc*surfaceBuffetMetric[iMarkerMonitoring];
          break;
      default:
          break;
    }
  }

}

void CNSSolver::SetRoeDissipation(CGeometry *geometry, CConfig *config){
  SU2_ZONE_SCOPED

  const unsigned short kindRoeDissipation = config->GetKindRoeLowDiss();

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {

    if (kindRoeDissipation == FD || kindRoeDissipation == FD_DUCROS){

      su2double wallDistance = geometry->nodes->GetWallDistance(iPoint);

      nodes->SetRoeDissipationFD(iPoint, wallDistance);

    } else if (kindRoeDissipation == NTS || kindRoeDissipation == NTS_DUCROS) {

      const su2double delta = geometry->nodes->GetMaxLength(iPoint);
      assert(delta > 0 && "Delta must be initialized and non-negative");
      nodes->SetRoeDissipationNTS(iPoint, delta, config->GetConstDES());
    }
  }
  END_SU2_OMP_FOR

}

void CNSSolver::AddDynamicGridResidualContribution(unsigned long iPoint, unsigned long pointNormal,
                                                   const CGeometry* geometry,  const su2double* unitNormal,
                                                   su2double area, const su2double* gridVel,
                                                   su2double** valJacobianI, su2double& valResConv,
                                                   su2double& valResVisc) const {
  SU2_ZONE_SCOPED

  su2double projGridVel = area * GeometryToolbox::DotProduct(nDim, gridVel, unitNormal);

  /*--- Retrieve other primitive quantities and viscosities ---*/

  su2double density = nodes->GetDensity(iPoint);
  su2double pressure = nodes->GetPressure(iPoint);
  su2double laminarViscosity = nodes->GetLaminarViscosity(iPoint);
  su2double eddyViscosity = nodes->GetEddyViscosity(iPoint);
  su2double totalViscosity = laminarViscosity + eddyViscosity;

  /*--- Compute the viscous stress tensor ---*/

  su2double tau[MAXNDIM][MAXNDIM] = {{0.0}};
  CNumerics::ComputeStressTensor(nDim, tau, nodes->GetVelocityGradient(iPoint), totalViscosity);

  /*--- Dot product of the stress tensor with the grid velocity ---*/

  su2double tauVel[MAXNDIM] = {0.0};
  for (auto iDim = 0u; iDim < nDim; iDim++)
    tauVel[iDim] = GeometryToolbox::DotProduct(nDim, tau[iDim], gridVel);

  /*--- Compute the convective and viscous residuals (energy eqn.) ---*/

  valResConv += pressure*projGridVel;
  valResVisc += GeometryToolbox::DotProduct(nDim, tauVel, unitNormal) * area;

  /*--- Implicit Jacobian contributions due to moving walls ---*/

  if (valJacobianI != nullptr) {

    /*--- Jacobian contribution related to the pressure term ---*/

    su2double gridVel2 = GeometryToolbox::SquaredNorm(nDim, gridVel);

    valJacobianI[nDim+1][0] += 0.5*(gamma-1.0)*gridVel2*projGridVel;

    for (auto jDim = 0u; jDim < nDim; jDim++)
      valJacobianI[nDim+1][jDim+1] += -(gamma-1.0)*gridVel[jDim]*projGridVel;

    valJacobianI[nDim+1][nDim+1] += (gamma-1.0)*projGridVel;

    /*--- Now the Jacobian contribution related to the shear stress ---*/

    /*--- Get coordinates of i & nearest normal and compute distance ---*/

    const auto coordI = geometry->nodes->GetCoord(iPoint);
    const auto coordJ = geometry->nodes->GetCoord(pointNormal);

    su2double distIj = GeometryToolbox::Distance(nDim, coordI, coordJ);

    const su2double theta2 = 1.0;

    su2double factor = totalViscosity*area/(density*distIj);

    if (nDim == 2) {
      su2double thetax = theta2 + unitNormal[0]*unitNormal[0]/3.0;
      su2double thetay = theta2 + unitNormal[1]*unitNormal[1]/3.0;

      su2double etaz = unitNormal[0]*unitNormal[1]/3.0;

      su2double pix = gridVel[0]*thetax + gridVel[1]*etaz;
      su2double piy = gridVel[0]*etaz   + gridVel[1]*thetay;

      valJacobianI[nDim+1][0] += factor*(-pix*gridVel[0]+piy*gridVel[1]);
      valJacobianI[nDim+1][1] += factor*pix;
      valJacobianI[nDim+1][2] += factor*piy;
    }
    else {
      su2double thetax = theta2 + unitNormal[0]*unitNormal[0]/3.0;
      su2double thetay = theta2 + unitNormal[1]*unitNormal[1]/3.0;
      su2double thetaz = theta2 + unitNormal[2]*unitNormal[2]/3.0;

      su2double etaz = unitNormal[0]*unitNormal[1]/3.0;
      su2double etax = unitNormal[1]*unitNormal[2]/3.0;
      su2double etay = unitNormal[0]*unitNormal[2]/3.0;

      su2double pix = gridVel[0]*thetax + gridVel[1]*etaz   + gridVel[2]*etay;
      su2double piy = gridVel[0]*etaz   + gridVel[1]*thetay + gridVel[2]*etax;
      su2double piz = gridVel[0]*etay   + gridVel[1]*etax   + gridVel[2]*thetaz;

      valJacobianI[nDim+1][0] += factor*(-pix*gridVel[0]+piy*gridVel[1]+piz*gridVel[2]);
      valJacobianI[nDim+1][1] += factor*pix;
      valJacobianI[nDim+1][2] += factor*piy;
      valJacobianI[nDim+1][3] += factor*piz;
    }
  }
}

void CNSSolver::BCHeatFluxWall(CGeometry *geometry, CSolver**, CNumerics*,
                                 CNumerics*, CConfig *config, unsigned short marker) {
  SU2_ZONE_SCOPED

  BCHeatFluxWallGeneric(geometry, config, marker, HEAT_FLUX);
}

void CNSSolver::BCHeatTransferWall(const CGeometry *geometry, const CConfig *config, const unsigned short marker) {
  SU2_ZONE_SCOPED

  BCHeatFluxWallGeneric(geometry, config, marker, HEAT_TRANSFER);
}

void CNSSolver::BCHeatFluxWallGeneric(const CGeometry* geometry, const CConfig* config, unsigned short marker,
                                         unsigned short kindBoundary) {
  SU2_ZONE_SCOPED
  /*--- Identify the boundary by string name and get the specified wall
   heat flux from config as well as the wall function treatment. ---*/

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const auto markerTag = config->GetMarkerAllTagBound(marker);

  /*--- Get the specified wall heat flux, temperature or heat transfer coefficient from config ---*/

  su2double wallHeatFlux = 0.0, tinfinity = 0.0, transferCoefficient = 0.0;

  if (kindBoundary == HEAT_FLUX) {
    wallHeatFlux = config->GetWallHeatFlux(markerTag) / config->GetHeatFluxRef();
    if (config->GetIntegratedHeatFlux()) {
      wallHeatFlux /= geometry->GetSurfaceArea(config, marker);
    }
  } else if (kindBoundary == HEAT_TRANSFER) {
    /*--- The required heatflux will be computed for each iPoint individually based on local Temperature. ---*/
    transferCoefficient = config->GetWallHeatTransferCoefficient(markerTag) * config->GetTemperatureRef() /
                           config->GetHeatFluxRef();
    tinfinity = config->GetWallHeatTransferTemperature(markerTag) / config->GetTemperatureRef();
  }

//  Wall_Function = config->GetWallFunction_Treatment(markerTag);
//  if (Wall_Function != WALL_FUNCTION::NONE) {
//    SU2_MPI::Error("Wall function treatment not implemented yet", CURRENT_FUNCTION);
//  }

  /*--- Jacobian, initialized to zero if needed. ---*/
  su2double **valJacobianI = nullptr;
  if ((dynamicGrid || (kindBoundary == HEAT_TRANSFER)) && implicit) {
    valJacobianI = new su2double* [nVar];
    for (auto iVar = 0u; iVar < nVar; iVar++)
      valJacobianI[iVar] = new su2double [nVar] ();
  }

  /*--- Loop over all of the vertices on this boundary marker ---*/

  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) {

    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Check if the node belongs to the domain (i.e, not a halo node) ---*/

    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- If it is a customizable patch, retrieve the specified wall heat flux. ---*/

    if (config->GetMarkerAllPyCustom(marker))
      wallHeatFlux = geometry->GetCustomBoundaryHeatFlux(marker, iVertex) / config->GetHeatFluxRef();
    else if (kindBoundary == HEAT_TRANSFER) {
      const su2double twall = nodes->GetTemperature(iPoint);
      wallHeatFlux = transferCoefficient * (tinfinity - twall);
    }

    /*--- Compute dual-grid area and boundary normal ---*/

    const auto normal = geometry->vertex[marker][iVertex]->GetNormal();

    su2double area = GeometryToolbox::Norm(nDim, normal);

    su2double unitNormal[MAXNDIM] = {0.0};
    for (auto iDim = 0u; iDim < nDim; iDim++)
      unitNormal[iDim] = -normal[iDim]/area;

    /*--- Apply a weak boundary condition for the energy equation.
     Compute the residual due to the prescribed heat flux.
     The convective part will be zero if the grid is not moving. ---*/

    su2double valResConv = 0.0;
    su2double valResVisc = wallHeatFlux * area;

    /*--- Impose the value of the velocity as a strong boundary
     condition (Dirichlet). Fix the velocity and remove any
     contribution to the residual at this node. ---*/

    if (dynamicGrid) {
      nodes->SetVelocityOld(iPoint, geometry->nodes->GetGridVel(iPoint));
    }
    else {
      su2double zero[MAXNDIM] = {0.0};
      nodes->SetVelocityOld(iPoint, zero);
    }

    for (auto iDim = 0u; iDim < nDim; iDim++)
      linSysRes(iPoint, iDim+1) = 0.0;
    nodes->SetVelResTruncErrorZero(iPoint);

    /*--- If the wall is moving, there are additional residual contributions
     due to pressure (p v_wall.n) and shear stress (tau.v_wall.n). ---*/

    if (dynamicGrid) {
      if (implicit) {
        for (auto iVar = 0u; iVar < nVar; ++iVar)
          valJacobianI[nDim+1][iVar] = 0.0;
      }

      const auto pointNormal = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

      AddDynamicGridResidualContribution(iPoint, pointNormal, geometry, unitNormal,
                                         area, geometry->nodes->GetGridVel(iPoint),
                                         valJacobianI, valResConv, valResVisc);
    }

    /*--- Convective and viscous contributions to the residual at the wall ---*/

    linSysRes(iPoint, nDim+1) += valResConv - valResVisc;

    /*--- Enforce the no-slip boundary condition in a strong way by
     modifying the velocity-rows of the Jacobian (1 on the diagonal).
     And add the contributions to the Jacobian due to energy. ---*/

    if (implicit) {
      if (kindBoundary == HEAT_TRANSFER){

        /*--- It is necessary to zero the jacobian entries of the energy equation. ---*/
        if (!dynamicGrid)
          for (auto iVar = 0u; iVar < nVar; ++iVar)
            valJacobianI[nDim+1][iVar] = 0.0;

        const su2double oneOnRho = 1.0 / nodes->GetDensity(iPoint);
        const su2double oneOnCv = (gamma - 1.0) / config->GetGasConstantND();
        const su2double vel2 = nodes->GetVelocity2(iPoint);
        const su2double dTdrho = oneOnRho * ( -tinfinity + oneOnCv * 0.5 * vel2);
        const su2double dTdrhoe = oneOnCv * oneOnRho;

        /*--- Total specific energy: e=c_v*T+1/2*v^2 => T=1/c_v(rho*e/rho - 1/2||rho v||^2/rho^2).
        Together with cv=R/(gamma-1) the following Jacobian contributions for the energy equation can be derived. ---*/
        valJacobianI[nDim+1][0] += transferCoefficient * dTdrho * area;

        for (unsigned short iDim = 0; iDim < nDim; iDim++)
          valJacobianI[nDim+1][iDim+1] -= transferCoefficient * dTdrhoe * nodes->GetVelocity(iPoint, iDim) * area;

        valJacobianI[nDim+1][nDim+1] += transferCoefficient * dTdrhoe * area;

      }
      if (dynamicGrid || (kindBoundary == HEAT_TRANSFER)) {
        jacobian.AddBlock2Diag(iPoint, valJacobianI);
      }

      for (auto iVar = 1u; iVar <= nDim; iVar++) {
        jacobian.DeleteValsRowi(iPoint, iVar);
      }
    }
  }
  END_SU2_OMP_FOR

  if (valJacobianI)
    for (auto iVar = 0u; iVar < nVar; iVar++)
      delete [] valJacobianI[iVar];
  delete [] valJacobianI;

}

su2double CNSSolver::GetCHTWallTemperature(const CConfig* config, unsigned short marker,
                                           unsigned long iVertex, su2double thermalConductivity,
                                           su2double distIj, su2double there,
                                           su2double temperatureRef) const {
  SU2_ZONE_SCOPED

  /*--- Compute the normal gradient in temperature using twall ---*/

  const su2double tconjugate = GetConjugateHeatVariable(marker, iVertex, 0) / temperatureRef;

  su2double twall = 0.0;

  if ((config->GetKindCHTCoupling() == ChtCoupling::AVERAGED_TEMPERATURE_NEUMANN_HEATFLUX) ||
      (config->GetKindCHTCoupling() == ChtCoupling::AVERAGED_TEMPERATURE_ROBIN_HEATFLUX)) {

    /*--- Compute wall temperature from both temperatures ---*/

    su2double hfFactorHere = thermalConductivity*config->GetViscosityRef()/distIj;
    su2double hfFactorConjugate = GetConjugateHeatVariable(marker, iVertex, 2);

    twall = (there*hfFactorHere + tconjugate*hfFactorConjugate)/(hfFactorHere + hfFactorConjugate);
  }
  else if ((config->GetKindCHTCoupling() == ChtCoupling::DIRECT_TEMPERATURE_NEUMANN_HEATFLUX) ||
           (config->GetKindCHTCoupling() == ChtCoupling::DIRECT_TEMPERATURE_ROBIN_HEATFLUX)) {

    /*--- (Directly) Set wall temperature to conjugate temperature. ---*/

    twall = tconjugate;
  }
  else {
    SU2_MPI::Error("Unknown CHT coupling method.", CURRENT_FUNCTION);
  }

  return twall;
}

void CNSSolver::BCIsothermalWallGeneric(CGeometry *geometry, CSolver **solverContainer,
                                           CNumerics *convNumerics, CNumerics *viscNumerics,
                                           CConfig *config, unsigned short marker, bool chtMode) {
  SU2_ZONE_SCOPED

  const bool implicit = (config->GetKindTimeIntScheme() == EULER_IMPLICIT);
  const su2double temperatureRef = config->GetTemperatureRef();
  const su2double valPrandtlTurb = config->GetPrandtlTurb();
  const su2double gasConstant = config->GetGasConstantND();

  /*--- Identify the boundary and retrieve the specified wall temperature from
   the config (for non-CHT problems) as well as the wall function treatment. ---*/

  const auto markerTag = config->GetMarkerAllTagBound(marker);
  su2double twall = 0.0;
  if (!chtMode) {
    twall = config->GetIsothermalTemperature(markerTag) / temperatureRef;
  }

//  Wall_Function = config->GetWallFunction_Treatment(markerTag);
//  if (Wall_Function != WALL_FUNCTION::NONE) {
//    SU2_MPI::Error("Wall function treatment not implemented yet", CURRENT_FUNCTION);
//  }

  su2double **valJacobianI = nullptr;
  if (implicit) {
    valJacobianI = new su2double* [nVar];
    for (auto iVar = 0u; iVar < nVar; iVar++)
      valJacobianI[iVar] = new su2double [nVar] ();
  }

  /*--- Loop over boundary points ---*/

  SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
  for (auto iVertex = 0u; iVertex < geometry->nVertex[marker]; iVertex++) {

    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    if (!geometry->nodes->GetDomain(iPoint)) continue;

    /*--- Compute dual-grid area and boundary normal ---*/

    const auto normal = geometry->vertex[marker][iVertex]->GetNormal();

    su2double area = GeometryToolbox::Norm(nDim, normal);

    su2double unitNormal[MAXNDIM] = {0.0};
    for (auto iDim = 0u; iDim < nDim; iDim++)
      unitNormal[iDim] = -normal[iDim]/area;

    /*--- Compute closest normal neighbor ---*/

    const auto pointNormal = geometry->vertex[marker][iVertex]->GetNormalNeighbor();

    /*--- Get coordinates of i & nearest normal and compute distance ---*/

    const auto coordI = geometry->nodes->GetCoord(iPoint);
    const auto coordJ = geometry->nodes->GetCoord(pointNormal);
    const su2double distIj = GeometryToolbox::NormalDistance(nDim, unitNormal, coordI, coordJ);

    /*--- Store the corrected velocity at the wall which will
     be zero (v = 0), unless there is grid motion (v = u_wall)---*/

    if (dynamicGrid) {
      nodes->SetVelocityOld(iPoint, geometry->nodes->GetGridVel(iPoint));
    } else {
      su2double zero[MAXNDIM] = {0.0};
      nodes->SetVelocityOld(iPoint, zero);
    }

    for (auto iDim = 0u; iDim < nDim; iDim++) linSysRes(iPoint, iDim+1) = 0.0;
    nodes->SetVelResTruncErrorZero(iPoint);

    /*--- Get transport coefficients ---*/

    su2double cp = nodes->GetSpecificHeatCp(iPoint);
    su2double eddyViscosity       = nodes->GetEddyViscosity(iPoint);
    su2double thermalConductivity = nodes->GetThermalConductivity(iPoint) + cp * eddyViscosity / valPrandtlTurb;

    // work in progress on real-gases...
    //thermal_conductivity = nodes->GetThermalConductivity(iPoint);
    //Cp = nodes->GetSpecificHeatCp(iPoint);
    //thermal_conductivity += Cp*eddy_viscosity/valPrandtlTurb;

    /*--- If it is a customizable or CHT patch, retrieve the specified wall temperature. ---*/

    const su2double there = nodes->GetTemperature(pointNormal);

    if (chtMode) {
      twall = GetCHTWallTemperature(config, marker, iVertex, distIj,
                                    thermalConductivity, there, temperatureRef);
    } else if (config->GetMarkerAllPyCustom(marker)) {
      twall = geometry->GetCustomBoundaryTemperature(marker, iVertex) / temperatureRef;
    }

    /*--- Compute the normal gradient in temperature using twall ---*/

    su2double dTdn = -(there - twall)/distIj;

    /*--- Apply a weak boundary condition for the energy equation.
     Compute the residual due to the prescribed heat flux. ---*/

    su2double valResConv = 0.0;
    su2double valResVisc = thermalConductivity * dTdn * area;

    /*--- Calculate Jacobian for implicit time stepping ---*/

    if (implicit) {

      /*--- Add contributions to the Jacobian from the weak enforcement of the energy equations. ---*/

      su2double density = nodes->GetDensity(iPoint);
      su2double vel2 = GeometryToolbox::SquaredNorm(nDim, &nodes->GetPrimitive(iPoint)[primIdx.Velocity()]);
      su2double dTdrho = 1.0/density * ( -twall + (gamma-1.0)/gasConstant*(vel2/2.0) );

      valJacobianI[nDim+1][0] = thermalConductivity/distIj * dTdrho * area;

      for (auto jDim = 0u; jDim < nDim; jDim++)
        valJacobianI[nDim+1][jDim+1] = 0.0;

      valJacobianI[nDim+1][nDim+1] = thermalConductivity/distIj * (gamma-1.0)/(gasConstant*density) * area;
    }

    /*--- If the wall is moving, there are additional residual contributions
     due to pressure (p v_wall.n) and shear stress (tau.v_wall.n). ---*/

    if (dynamicGrid) {
      AddDynamicGridResidualContribution(iPoint, pointNormal, geometry, unitNormal,
                                         area, geometry->nodes->GetGridVel(iPoint),
                                         valJacobianI, valResConv, valResVisc);
    }

    /*--- Convective and viscous contributions to the residual at the wall ---*/

    linSysRes(iPoint, nDim+1) += valResConv - valResVisc;

    /*--- Enforce the no-slip boundary condition in a strong way by
     modifying the velocity-rows of the Jacobian (1 on the diagonal).
     And add the contributions to the Jacobian due to energy. ---*/

    if (implicit) {
      jacobian.AddBlock2Diag(iPoint, valJacobianI);

      for (auto iVar = 1u; iVar <= nDim; iVar++) {
        jacobian.DeleteValsRowi(iPoint, iVar);
      }
    }
  }
  END_SU2_OMP_FOR

  if (valJacobianI)
    for (auto iVar = 0u; iVar < nVar; iVar++)
      delete [] valJacobianI[iVar];
  delete [] valJacobianI;

}

void CNSSolver::BCIsothermalWall(CGeometry *geometry, CSolver **solverContainer, CNumerics *convNumerics,
                                   CNumerics *viscNumerics, CConfig *config, unsigned short marker) {
  SU2_ZONE_SCOPED
  BCIsothermalWallGeneric(geometry, solverContainer, convNumerics, viscNumerics, config, marker);
}

void CNSSolver::BCConjugateHeatInterface(CGeometry *geometry, CSolver **solverContainer, CNumerics *convNumerics,
                                           CConfig *config, unsigned short marker) {
  SU2_ZONE_SCOPED
  BCIsothermalWallGeneric(geometry, solverContainer, convNumerics, nullptr, config, marker, true);
}

void CNSSolver::SetTauWallWF(CGeometry *geometry, CSolver **solverContainer, const CConfig *config) {
  SU2_ZONE_SCOPED
  /*---
   The wall function implemented herein is based on Nichols and Nelson, AIAA J. v32 n6 2004.
   ---*/

  unsigned long notConvergedCounter = 0;  /*--- counts the number of wall cells that are not converged ---*/
  unsigned long smallYPlusCounter = 0;    /*--- counts the number of wall cells where y+ < 5 ---*/

  const su2double gasConstant = config->GetGasConstantND();
  const su2double cp = (gamma / gammaMinusOne) * gasConstant;
  const unsigned short maxIter = config->GetwallModelMaxIter();
  const su2double relax = config->GetwallModelRelFac();

  /*--- Compute the recovery factor
   * use Molecular (Laminar) Prandtl number (see Nichols & Nelson, nomenclature ) ---*/

  const su2double recovery = pow(config->GetPrandtlLam(), (1.0/3.0));

  /*--- Typical constants from boundary layer theory ---*/

  const su2double kappa = config->GetwallModelKappa();
  const su2double b = config->GetwallModelB();

  for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {

    if (!config->GetViscousWall(iMarker)) continue;

    /*--- Identify the boundary by string name ---*/

    const auto markerTag = config->GetMarkerAllTagBound(iMarker);

    /*--- Jump to another BC if it is not wall function ---*/

    if (config->GetWallFunctionTreatment(markerTag) != WallFunctions::STANDARD_FUNCTION)
      continue;

    /*--- Loop over all of the vertices on this boundary marker ---*/

    SU2_OMP_FOR_DYN(OMP_MIN_SIZE)
    for (auto iVertex = 0u; iVertex < geometry->nVertex[iMarker]; iVertex++) {

      const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
      const auto pointNormal = geometry->vertex[iMarker][iVertex]->GetNormalNeighbor();

      /*--- On the finest mesh compute also on halo nodes to avoid communication of tau wall. ---*/
      if ((!geometry->nodes->GetDomain(iPoint)) && !(mgLevel==MESH_0)) continue;

      /*--- Get coordinates of the current vertex and nearest normal point ---*/

      const auto coord = geometry->nodes->GetCoord(iPoint);
      const auto coordNormal = geometry->nodes->GetCoord(pointNormal);

      /*--- Compute dual-grid area and boundary normal ---*/

      const auto normal = geometry->vertex[iMarker][iVertex]->GetNormal();

      const su2double area = GeometryToolbox::Norm(nDim, normal);

      su2double unitNormal[MAXNDIM] = {0.0};
      for (auto iDim = 0u; iDim < nDim; iDim++)
        unitNormal[iDim] = -normal[iDim]/area;

      /*--- Get the velocity, pressure, and temperature at the nearest
       (normal) interior point. ---*/

      su2double vel[MAXNDIM] = {0.0};
      for (auto iDim = 0u; iDim < nDim; iDim++)
        vel[iDim] = nodes->GetVelocity(pointNormal,iDim);

      /*--- Compute the wall-parallel velocity at first point off the wall ---*/

      const su2double velNormal = GeometryToolbox::DotProduct(int(MAXNDIM), vel, unitNormal);

      su2double velTang[MAXNDIM] = {0.0};
      for (auto iDim = 0u; iDim < nDim; iDim++)
        velTang[iDim] = vel[iDim] - velNormal*unitNormal[iDim];

      const su2double velTangMod = GeometryToolbox::Norm(int(MAXNDIM), velTang);

      /*--- Compute normal distance of the interior point from the wall ---*/
      const su2double wallDistMod = GeometryToolbox::Distance(nDim, coord, coordNormal);

      su2double tWall = nodes->GetTemperature(iPoint);
      const su2double conductivityWall = nodes->GetThermalConductivity(iPoint);

      /*--- If a wall temperature was given, we compute the local heat flux using k*dT/dn ---*/

      su2double qW = 0.0;

      if (config->GetMarkerAllKindBC(iMarker) == HEAT_FLUX) {
        qW = config->GetWallHeatFlux(markerTag) / config->GetHeatFluxRef();
      }

      /*--- Extrapolate the pressure from the interior & compute the
       wall density using the equation of state ---*/

      const su2double pNormal = nodes->GetPressure(pointNormal);
      const su2double tNormal = nodes->GetTemperature(pointNormal);
      const su2double pWall = pNormal;

      /*--- Compressible formulation ---*/

      su2double densityWall = pWall / (gasConstant * tWall);
      const su2double lamViscNormal = nodes->GetLaminarViscosity(pointNormal);

      /*--- Compute the shear stress at the wall in the regular fashion
       *    by using the stress tensor on the surface ---*/

      su2double tau[MAXNDIM][MAXNDIM] = {{0.0}};
      const su2double lamViscWall = nodes->GetLaminarViscosity(iPoint);
      su2double valEddyViscWall = nodes->GetEddyViscosity(iPoint);

      CNumerics::ComputeStressTensor(nDim, tau, nodes->GetVelocityGradient(iPoint), lamViscWall);

      su2double tauTangent[MAXNDIM] = {0.0};
      GeometryToolbox::TangentProjection(nDim, tau, unitNormal, tauTangent);

      const su2double valWallShearStress = GeometryToolbox::Norm(int(MAXNDIM), tauTangent);

      /*--- Calculate the quantities from boundary layer theory and
       *    iteratively solve for a new wall shear stress. Use the current wall
       *    shear stress as a starting guess for the wall function. ---*/

      unsigned long counter = 0;
      su2double diff = 1.0;
      su2double valUTau = max(1.0e-6,sqrt(valWallShearStress/densityWall));
      /*--- Use minimum y+ as defined in the config, in case the routine below for computing y+ does not converge ---*/
      su2double valYPlus = 0.99*config->GetwallModelMinYPlus(); // use clipping value as minimum

      const su2double yPlusStart = densityWall * valUTau * wallDistMod / lamViscWall;

      /*--- Automatic switch off when y+ < "limit" according to Nichols & Nelson (2004) ---*/

      if (yPlusStart < config->GetwallModelMinYPlus()) {
        smallYPlusCounter++;
        continue;
      }

      /*--- Convergence criterium for the Newton solver, note that 1e-10 is too large ---*/
      const su2double tol = 1e-12;
      while (fabs(diff) > tol) {

        /*--- Friction velocity and u+ ---*/

        const su2double uPlus = velTangMod/valUTau;

        /*--- Gamma, Beta, Q, and Phi, defined by Nichols & Nelson (2004) page 1108 ---*/

        const su2double gam  = recovery*valUTau*valUTau/(2.0*cp*tWall);
        const su2double beta = qW*lamViscWall/(densityWall*tWall*conductivityWall*valUTau);
        const su2double q    = sqrt(beta*beta + 4.0*gam);
        const su2double phi  = asin(-1.0*beta/q);

        /*--- Crocco-Busemann equation for wall temperature (eq. 11 of Nichols and Nelson) ---*/
        /*--- update T_Wall due to aerodynamic heating, unless the wall is isothermal      ---*/

        if (config->GetMarkerAllKindBC(iMarker) != ISOTHERMAL) {
          const su2double denum = (1.0 + beta*uPlus - gam*uPlus*uPlus);
          if (denum > EPS){
            tWall = tNormal / denum;
            nodes->SetTemperature(iPoint,tWall);
          }
          else {
            SU2_OMP_CRITICAL
            {
              cout << "Warning: T_Wall < 0 " << endl;
            }
            END_SU2_OMP_CRITICAL
          }
        }

        /*--- update of wall density using the wall temperature ---*/
        densityWall = pWall/(gasConstant*tWall);

        /*--- Y+ defined by White & Christoph (compressibility and heat transfer) negative value for (2.0*Gam*U_Plus - Beta)/Q ---*/

        const su2double yPlusWhite = exp((kappa/sqrt(gam))*(asin((2.0*gam*uPlus - beta)/q) - phi))*exp(-1.0*kappa*b);

        /*--- Spalding's universal form for the BL velocity with the
         *    outer velocity form of White & Christoph above. ---*/
        const su2double kUp = kappa*uPlus;
        valYPlus = uPlus + yPlusWhite - (exp(-1.0*kappa*b)* (1.0 + kUp + 0.5*kUp*kUp + kUp*kUp*kUp/6.0));

        const su2double dypwDyp = 2.0*yPlusWhite*(kappa*sqrt(gam)/q)*sqrt(1.0 - pow(2.0*gam*uPlus - beta,2.0)/(q*q));

        valEddyViscWall = lamViscWall*(1.0 + dypwDyp - kappa*exp(-1.0*kappa*b)*
                                         (1.0 + kappa*uPlus + kappa*kappa*uPlus*uPlus/2.0)
                                         - lamViscNormal/lamViscWall);
        valEddyViscWall = max(1.0e-6, valEddyViscWall);

        /* --- Define function for Newton method to zero --- */

        diff = (densityWall * valUTau * wallDistMod / lamViscWall) - valYPlus;

        /* --- Gradient of function defined above --- */

        const su2double gradDiff = densityWall * wallDistMod / lamViscWall + velTangMod / (valUTau * valUTau) +
                  kappa /(valUTau * sqrt(gam)) * asin(uPlus * sqrt(gam)) * yPlusWhite -
                  exp(-1.0 * b * kappa) * (0.5 * pow(velTangMod * kappa / valUTau, 3) +
                  pow(velTangMod * kappa / valUTau, 2) + velTangMod * kappa / valUTau) / valUTau;

        /* --- Newton Step --- */

        valUTau = valUTau - relax*(diff / gradDiff);

        counter++;
        if (counter > maxIter) {
          notConvergedCounter++;
          // use some safe values for convergence
          valYPlus = 30.0;
          valEddyViscWall = 1.0;
          valUTau = 1.0;
          break;
        }
      }

      /*--- Calculate an updated value for the wall shear stress
       *    using the y+ value, the definition of y+, and the definition of
       *    the friction velocity. ---*/

      yPlus[iMarker][iVertex] = valYPlus;
      eddyViscWall[iMarker][iVertex] = valEddyViscWall;
      uTau[iMarker][iVertex] = valUTau;

      const su2double tauWall = (1.0/densityWall)*pow(valYPlus*lamViscWall/wallDistMod,2.0);

      /*--- Store this value for the wall shear stress at the node.  ---*/

      nodes->SetTauWall(iPoint, tauWall);

    }
    END_SU2_OMP_FOR
  }

  if (config->GetCommLevel() == COMM_FULL) {
    static unsigned long globalCounter1, globalCounter2;

    OmpMasterAssignBarrier(globalCounter1,0, globalCounter2,0);

    AtomicAdd(notConvergedCounter, globalCounter1);
    AtomicAdd(smallYPlusCounter, globalCounter2);

    BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
      SU2_MPI::Allreduce(&globalCounter1, &notConvergedCounter, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
      SU2_MPI::Allreduce(&globalCounter2, &smallYPlusCounter, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());

      const bool writeIter = (config->GetInnerIter() % config->GetVolumeOutputFrequency(0) == 0);

      if (rank == MASTER_NODE && writeIter) {
        if (notConvergedCounter)
          cout << "Warning: Computation of wall coefficients (y+) did not converge in "
               << notConvergedCounter << " points." << endl;

        if (smallYPlusCounter)
          cout << "y+ < " << config->GetwallModelMinYPlus() << " in " << smallYPlusCounter
               << " points. No problem, but you can increase your near-wall mesh size." << endl;
      }
    }
    END_SU2_OMP_SAFE_GLOBAL_ACCESS
  }

}
