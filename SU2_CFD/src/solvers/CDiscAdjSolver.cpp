/*!
 * \file CDiscAdjSolver.cpp
 * \brief Main subroutines for solving the discrete adjoint problem.
 * \author T. Albring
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

#include "../../include/solvers/CDiscAdjSolver.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../../Common/include/parallelization/omp_structure.hpp"

CDiscAdjSolver::CDiscAdjSolver(CGeometry* geometry, CConfig* config, CSolver* directSol, unsigned short kindSolver,
                               unsigned short iMesh)
    : CSolver() {
  SU2_ZONE_SCOPED

  /*-- Store some information about direct solver ---*/

  kindDirectSolver = kindSolver;
  directSolver = directSol;

  adjoint = true;

  nVar = directSolver->GetnVar();
  nDim = geometry->GetnDim();

  nMarker = config->GetnMarkerAll();
  nPoint = geometry->GetnPoint();
  nPointDomain = geometry->GetnPointDomain();

  omp_chunk_size = ComputeStaticChunkSize(nPoint, omp_get_max_threads(), OMP_MAX_SIZE);

  /*--- Define some auxiliary vectors related to the residual ---*/

  residualRMS.resize(nVar, 1.0);
  residualMax.resize(nVar, 1.0);
  pointMax.resize(nVar, 0);
  pointMaxCoord.resize(nVar, nDim) = su2double(0.0);

  /*--- Define some auxiliary vectors related to the residual for problems with a BGS strategy---*/

  if (config->GetMultizoneResidual()) {
    residualBGS.resize(nVar, 1.0);
    residualMaxBGS.resize(nVar, 1.0);
    pointMaxBGS.resize(nVar, 0);
    pointMaxCoordBGS.resize(nVar, nDim) = su2double(0.0);
  }

  /*--- Sensitivity definition and coefficient in all the markers ---*/

  cSensitivity.resize(nMarker);
  for (auto iMarker = 0ul; iMarker < nMarker; iMarker++) {
    const auto nVertex = geometry->nVertex[iMarker];
    cSensitivity[iMarker].resize(nVertex, 0.0);
  }

  sensGeo.resize(config->GetnMarkerMonitoring(), 0.0);

  /*--- Initialize the discrete adjoint solution to zero everywhere. ---*/

  if (nVar > MAXNVAR) {
    SU2_MPI::Error("Oops! The CDiscAdjSolver static array sizes are not large enough.", CURRENT_FUNCTION);
  }

  vector<su2double> valSolution(nVar, 1e-16);
  nodes = new CDiscAdjVariable(valSolution.data(), nPoint, nDim, nVar, config);
  SetBaseClassPointerToNodes();

  /*--- Allocate extra solution variables, if any are in use. ---*/

  const auto nVarExtra = directSolver->RegisterSolutionExtra(true, config);
  nodes->AllocateAdjointSolutionExtra(nVarExtra);

  switch (kindDirectSolver) {
    case RUNTIME_FLOW_SYS:
      solverName = "ADJ.FLOW";
      break;
    case RUNTIME_HEAT_SYS:
      solverName = "ADJ.HEAT";
      break;
    case RUNTIME_TURB_SYS:
      solverName = "ADJ.TURB";
      break;
    case RUNTIME_SPECIES_SYS:
      solverName = "ADJ.SPECIES";
      break;
    case RUNTIME_RADIATION_SYS:
      solverName = "ADJ.RAD";
      break;
    default:
      solverName = "ADJ.SOL";
      break;
  }
}

CDiscAdjSolver::~CDiscAdjSolver() { delete nodes; }

void CDiscAdjSolver::SetRecording(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  const bool timeN1Needed = config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND;
  const bool timeNNeeded = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) || timeN1Needed;

  /*--- Reset the solution to the initial (converged) solution ---*/

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    directSolver->GetNodes()->SetSolution(iPoint, nodes->GetSolutionDirect(iPoint));
  }
  END_SU2_OMP_FOR

  if (timeNNeeded) {
    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
      for (auto iVar = 0u; iVar < nVar; iVar++) {
        AD::ResetInput(directSolver->GetNodes()->GetSolutionTimeN(iPoint)[iVar]);
      }
    }
    END_SU2_OMP_FOR
  }
  if (timeN1Needed) {
    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
      for (auto iVar = 0u; iVar < nVar; iVar++) {
        AD::ResetInput(directSolver->GetNodes()->GetSolutionTimeN1(iPoint)[iVar]);
      }
    }
    END_SU2_OMP_FOR
  }

  /*--- Set indices to zero ---*/

  RegisterVariables(geometry, config, true);
}

void CDiscAdjSolver::RegisterSolution(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  const bool timeN1Needed = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND);
  const bool timeNNeeded = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) || timeN1Needed;

  /*--- Register solution at all necessary time instances and other variables on the tape ---*/

  /*--- Boolean true indicates that an input is registered ---*/
  directSolver->GetNodes()->RegisterSolution(true);

  /*--- Register quantities that are no solver variables but further inputs/outputs of the (outer) iteration. ---*/
  directSolver->RegisterSolutionExtra(true, config);

  if (timeNNeeded) {
    directSolver->GetNodes()->RegisterSolutionTimeN();
  }

  if (timeN1Needed) {
    directSolver->GetNodes()->RegisterSolutionTimeN1();
  }
}

void CDiscAdjSolver::RegisterVariables(CGeometry* geometry, CConfig* config, bool reset) {
  SU2_ZONE_SCOPED

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    /*--- Register farfield values as input ---*/

    if ((config->GetKindRegime() == EnumRegime::COMPRESSIBLE) &&
        (kindDirectSolver == RUNTIME_FLOW_SYS && !config->GetBoolTurbomachinery())) {
      static bool valueIsSet = false;
      static double velocityRef = 0.0, velocityFreeStreamND = 0.0, alphaValue = 0.0, betaValue = 0.0, machValue = 0.0,
                    temperatureValue = 0.0, pressureValue = 0.0;
      if (!valueIsSet) {
        velocityRef = SU2_TYPE::GetValue(config->GetVelocityRef());
        velocityFreeStreamND = SU2_TYPE::GetValue(config->GetVelocityFreeStreamND()[0]);
        alphaValue = SU2_TYPE::GetValue(config->GetAoA()) * PI_NUMBER / 180.0;
        betaValue = SU2_TYPE::GetValue(config->GetAoS()) * PI_NUMBER / 180.0;
        machValue = SU2_TYPE::GetValue(config->GetMach());
        temperatureValue = SU2_TYPE::GetValue(config->GetTemperatureFreeStreamND());
        pressureValue = SU2_TYPE::GetValue(config->GetPressureFreeStreamND());
        valueIsSet = true;
      }

      alpha = alphaValue;
      beta = betaValue;
      mach = machValue;
      pressure = pressureValue;
      temperature = temperatureValue;

      double soundSpeed = 0.0;
      if (nDim == 2) {
        soundSpeed = velocityFreeStreamND * velocityRef / (cos(alphaValue) * machValue);
      }
      if (nDim == 3) {
        soundSpeed = velocityFreeStreamND * velocityRef / (cos(alphaValue) * cos(betaValue) * machValue);
      }

      /*--- Register the variables for AD. ---*/

      if (!reset) {
        AD::RegisterInput(mach);
        AD::RegisterInput(alpha);
        AD::RegisterInput(temperature);
        AD::RegisterInput(pressure);
      }

      /*--- Set the free stream velocity (now using the registered values for Alpha, Beta and Mach). ---*/

      if (nDim == 2) {
        config->GetVelocityFreeStreamND()[0] = cos(alpha) * mach * soundSpeed / velocityRef;
        config->GetVelocityFreeStreamND()[1] = sin(alpha) * mach * soundSpeed / velocityRef;
      }
      if (nDim == 3) {
        config->GetVelocityFreeStreamND()[0] = cos(alpha) * cos(beta) * mach * soundSpeed / velocityRef;
        config->GetVelocityFreeStreamND()[1] = sin(beta) * mach * soundSpeed / velocityRef;
        config->GetVelocityFreeStreamND()[2] = sin(alpha) * cos(beta) * mach * soundSpeed / velocityRef;
      }

      /*--- Set the freestream values in the direct solver (now using the registered values for Temperature and
       * Pressure). ---*/

      directSolver->SetTemperatureInf(temperature);
      directSolver->SetPressureInf(pressure);
    }

    if ((config->GetKindRegime() == EnumRegime::COMPRESSIBLE) && (kindDirectSolver == RUNTIME_FLOW_SYS) &&
        config->GetBoolTurbomachinery()) {
      static bool valueIsSet = false;
      static double bPressureValue = 0.0, temperatureValue = 0.0;
      if (!valueIsSet) {
        bPressureValue = SU2_TYPE::GetValue(config->GetPressureOutBC());
        temperatureValue = SU2_TYPE::GetValue(config->GetTotalTemperatureInBC());
        valueIsSet = true;
      }

      bPressure = bPressureValue;
      temperature = temperatureValue;

      /*--- Register the variables for AD. ---*/

      if (!reset) {
        AD::RegisterInput(bPressure);
        AD::RegisterInput(temperature);
      }

      config->SetPressureOutBC(bPressure);
      config->SetTotalTemperatureInBC(temperature);
    }

    /*--- Register incompressible initialization values as input ---*/

    if ((config->GetKindRegime() == EnumRegime::INCOMPRESSIBLE) &&
        ((kindDirectSolver == RUNTIME_FLOW_SYS && (!config->GetBoolTurbomachinery())))) {
      static bool valueIsSet = false;
      static double modVelValue = 0.0, bPressureValue = 0.0, temperatureValue = 0.0;

      /*--- Access the velocity (or pressure) and temperature at the
      inlet BC and the back pressure at the outlet. Note that we are
      assuming that have internal flow, which will be true for the
      majority of cases. External flows with far-field BCs will report
      zero for these sensitivities. ---*/

      if (!valueIsSet) {
        modVelValue = SU2_TYPE::GetValue(config->GetIncInletBC());
        bPressureValue = SU2_TYPE::GetValue(config->GetIncPressureOutBC());
        temperatureValue = SU2_TYPE::GetValue(config->GetIncTemperatureBC());
        valueIsSet = true;
      }

      modVel = modVelValue;
      bPressure = bPressureValue;
      temperature = temperatureValue;

      /*--- Register the variables for AD. ---*/

      if (!reset) {
        AD::RegisterInput(modVel);
        AD::RegisterInput(bPressure);
        AD::RegisterInput(temperature);
      }

      /*--- Set the BC values in the config class. ---*/

      config->SetIncInletBC(modVel);
      config->SetIncPressureOutBC(bPressure);
      config->SetIncTemperatureBC(temperature);
    }

    /*--- Register incompressible radiation values as input ---*/

    if ((config->GetKindRegime() == EnumRegime::INCOMPRESSIBLE) &&
        ((kindDirectSolver == RUNTIME_RADIATION_SYS && (!config->GetBoolTurbomachinery())))) {
      /*--- Access the nondimensional freestream temperature. ---*/

      static bool valueIsSet = false;
      static double temperatureRadValue = 0.0;
      if (!valueIsSet) {
        temperatureRadValue = SU2_TYPE::GetValue(config->GetTemperatureFreeStreamND());
        valueIsSet = true;
      }
      temperatureRad = temperatureRadValue;

      /*--- Register the variables for AD. ---*/

      if (!reset) {
        AD::RegisterInput(temperatureRad);
      }

      /*--- Set the temperature at infinity in the direct solver class. ---*/

      directSolver->SetTemperatureInf(temperatureRad);
    }

    /*--- Here it is possible to register other variables as input that influence the flow solution
     * and thereby also the objective function. The adjoint values (i.e. the derivatives) can be
     * extracted in the ExtractAdjointVariables routine. ---*/
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS
}

void CDiscAdjSolver::RegisterOutput(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Register variables as output of the solver iteration. Boolean false indicates that an output is registered ---*/

  directSolver->GetNodes()->RegisterSolution(false);

  directSolver->RegisterSolutionExtra(false, config);
}

void CDiscAdjSolver::ExtractAdjointSolution(CGeometry* geometry, CConfig* config, bool crossTerm) {
  SU2_ZONE_SCOPED

  const bool timeN1Needed = config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND;
  const bool timeNNeeded = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) || timeN1Needed;

  const su2double relax = (config->GetInnerIter() == 0) ? 1.0 : config->GetRelaxationFactorAdjoint();

  /*--- Thread-local residual variables. ---*/
  su2double resMax[MAXNVAR] = {0.0}, resRMS[MAXNVAR] = {0.0};
  unsigned long idxMax[MAXNVAR] = {0};

  /*--- Set the old solution and compute residuals. ---*/

  if (!config->GetMultizoneProblem()) nodes->SetOldSolution();

  AD::BeginUseAdjoints();

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    /*--- Extract the adjoint solution ---*/

    su2double valSolution[MAXNVAR] = {0.0};
    directSolver->GetNodes()->GetAdjointSolution(iPoint, valSolution);

    /*--- Relax and store the adjoint solution, compute the residuals. ---*/

    for (auto iVar = 0u; iVar < nVar; iVar++) {
      su2double valResidual = valSolution[iVar] - nodes->GetSolutionOld(iPoint, iVar);
      nodes->AddSolution(iPoint, iVar, relax * valResidual);

      if (iPoint < nPointDomain) {
        /*--- "Add" valResidual at (iPoint,iVar) to local valResidual variables. ---*/
        ResidualReductionsPerThread(iPoint, iVar, valResidual, resRMS, resMax, idxMax);
      }
    }
  }
  END_SU2_OMP_FOR

  AD::EndUseAdjoints();

  directSolver->ExtractAdjointSolutionExtra(nodes->GetSolutionExtra(), config);

  /*--- Residuals and time_n terms are not needed when evaluating multizone cross terms. ---*/
  if (crossTerm) return;

  /*--- "Add" residuals from all threads to global residual variables. ---*/
  ResidualReductionsFromAllThreads(geometry, config, resRMS, resMax, idxMax);

  SU2_OMP_MASTER {
    SetIterLinSolver(directSolver->system.GetIterations());
    SetResLinSolver(directSolver->system.GetResidual());
  }
  END_SU2_OMP_MASTER

  /*--- Extract and store the adjoint of the primal solution at time n ---*/
  if (timeNNeeded) {
    AD::BeginUseAdjoints();

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
      su2double valSolution[MAXNVAR] = {0.0};
      directSolver->GetNodes()->GetAdjointSolutionTimeN(iPoint, valSolution);
      nodes->SetSolutionTimeN(iPoint, valSolution);
    }
    END_SU2_OMP_FOR

    AD::EndUseAdjoints();
  }

  /*--- Extract and store the adjoint of the primal solution at time n-1 ---*/
  if (timeN1Needed) {
    AD::BeginUseAdjoints();

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
      su2double valSolution[MAXNVAR] = {0.0};
      directSolver->GetNodes()->GetAdjointSolutionTimeN1(iPoint, valSolution);
      nodes->SetSolutionTimeN1(iPoint, valSolution);
    }
    END_SU2_OMP_FOR

    AD::EndUseAdjoints();
  }
}

void CDiscAdjSolver::ExtractAdjointVariables(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    /*--- Extract the adjoint values of the farfield values ---*/

    if ((config->GetKindRegime() == EnumRegime::COMPRESSIBLE) && (kindDirectSolver == RUNTIME_FLOW_SYS) &&
        !config->GetBoolTurbomachinery()) {
      su2double localSensPress, localSensTemp, localSensAoA, localSensMach;

      localSensMach = SU2_TYPE::GetDerivative(mach);
      localSensAoA = SU2_TYPE::GetDerivative(alpha);
      localSensTemp = SU2_TYPE::GetDerivative(temperature);
      localSensPress = SU2_TYPE::GetDerivative(pressure);

      SU2_MPI::Allreduce(&localSensMach, &totalSensMach, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
      SU2_MPI::Allreduce(&localSensAoA, &totalSensAoA, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
      SU2_MPI::Allreduce(&localSensTemp, &totalSensTemp, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
      SU2_MPI::Allreduce(&localSensPress, &totalSensPress, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    }

    if ((config->GetKindRegime() == EnumRegime::COMPRESSIBLE) && (kindDirectSolver == RUNTIME_FLOW_SYS) &&
        config->GetBoolTurbomachinery()) {
      su2double localSensBPress, localSensTemperature;

      localSensBPress = SU2_TYPE::GetDerivative(bPressure);
      localSensTemperature = SU2_TYPE::GetDerivative(temperature);

      SU2_MPI::Allreduce(&localSensBPress, &totalSensBPress, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
      SU2_MPI::Allreduce(&localSensTemperature, &totalSensTemp, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    }

    if ((config->GetKindRegime() == EnumRegime::INCOMPRESSIBLE) &&
        (kindDirectSolver == RUNTIME_FLOW_SYS && (!config->GetBoolTurbomachinery()))) {
      su2double localSensModVel, localSensBPress, localSensTemp;

      localSensModVel = SU2_TYPE::GetDerivative(modVel);
      localSensBPress = SU2_TYPE::GetDerivative(bPressure);
      localSensTemp = SU2_TYPE::GetDerivative(temperature);

      SU2_MPI::Allreduce(&localSensModVel, &totalSensModVel, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
      SU2_MPI::Allreduce(&localSensBPress, &totalSensBPress, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
      SU2_MPI::Allreduce(&localSensTemp, &totalSensTemp, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
    }

    if ((config->GetKindRegime() == EnumRegime::INCOMPRESSIBLE) &&
        (kindDirectSolver == RUNTIME_RADIATION_SYS && (!config->GetBoolTurbomachinery()))) {
      su2double localSensTempRad;
      localSensTempRad = SU2_TYPE::GetDerivative(temperatureRad);

      SU2_MPI::Allreduce(&localSensTempRad, &totalSensTempRad, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

      /*--- Store it in the Total_Sens_Temp container so it's accessible without the need of a new method ---*/
      totalSensTemp = totalSensTempRad;
    }

    /*--- Extract here the adjoint values of everything else that is registered as input in RegisterInput. ---*/
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS
}

void CDiscAdjSolver::SetAdjointOutput(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  const bool dualTime = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST ||
                         config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND);
  const bool multizone = config->GetMultizoneProblem();

  /*--- Local container to manipulate the adjoint solution. ---*/
  su2double valSolution[MAXNVAR] = {0.0};

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
    /*--- Get and store the adjoint solution of a point. ---*/
    for (auto iVar = 0u; iVar < nVar; iVar++) {
      valSolution[iVar] = nodes->GetSolution(iPoint, iVar);
    }

    /*--- Add dual time contributions to the adjoint solution. Two terms stored for DT-2nd-order. ---*/
    if (dualTime && !multizone) {
      for (auto iVar = 0u; iVar < nVar; iVar++) {
        valSolution[iVar] += nodes->GetDualTimeDerivative(iPoint, iVar);
      }
    }

    /*--- Set the adjoint values of the primal solution. ---*/

    directSolver->GetNodes()->SetAdjointSolution(iPoint, valSolution);
  }
  END_SU2_OMP_FOR

  directSolver->SetAdjointSolutionExtra(nodes->GetSolutionExtra(), config);
}

void CDiscAdjSolver::SetSensitivity(CGeometry* geometry, CConfig* config, CSolver*) {
  SU2_ZONE_SCOPED

  AD::BeginUseAdjoints();

  SU2_OMP_PARALLEL {
    const bool timeStepping = (config->GetTimeMarching() != TimeMarching::STEADY);
    const su2double eps = config->GetAdjSharpLimiterCoeff() * config->GetRefElemLength();

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPoint; iPoint++) {
      auto coord = geometry->nodes->GetCoord(iPoint);

      for (auto iDim = 0u; iDim < nDim; iDim++) {
        su2double sensitivity = geometry->nodes->GetAdjointSolution(iPoint, iDim);
        AD::ResetInput(coord[iDim]);

        /*--- If sharp edge, set the sensitivity to 0 on that region ---*/

        if (config->GetSensRemoveSharp() && geometry->nodes->GetSharpEdgeDistance(iPoint) < eps) {
          sensitivity = 0.0;
        }
        if (!timeStepping) {
          nodes->SetSensitivity(iPoint, iDim, sensitivity);
        } else {
          nodes->SetSensitivity(iPoint, iDim, nodes->GetSensitivity(iPoint, iDim) + sensitivity);
        }
      }
    }
    END_SU2_OMP_FOR

    SetSurfaceSensitivity(geometry, config);
  }
  END_SU2_OMP_PARALLEL

  AD::EndUseAdjoints();
}

void CDiscAdjSolver::SetSurfaceSensitivity(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  SU2_OMP_MASTER
  for (auto& x : sensGeo) x = 0.0;
  END_SU2_OMP_MASTER

  /*--- Loop over boundary markers to select those for Euler walls and NS walls ---*/

  for (auto iMarker = 0ul; iMarker < nMarker; iMarker++) {
    if (!config->GetSolidWall(iMarker)) continue;

    su2double sens = 0.0;

    SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
    for (auto iVertex = 0ul; iVertex < geometry->GetnVertex(iMarker); iVertex++) {
      /*--- Projection of the gradient calculated with AD onto the normal vector of the surface ---*/

      const auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
      const auto normal = geometry->vertex[iMarker][iVertex]->GetNormal();

      su2double sensVertex = 0.0;
      for (auto iDim = 0u; iDim < nDim; iDim++) {
        sensVertex += normal[iDim] * nodes->GetSensitivity(iPoint, iDim);
      }
      sensVertex /= GeometryToolbox::Norm(nDim, normal);

      cSensitivity[iMarker][iVertex] = -sensVertex;
      sens += pow(sensVertex, 2);
    }
    END_SU2_OMP_FOR

    if (config->GetMarkerAllMonitoring(iMarker) == NO) continue;

    /*--- Compute sensitivity for each surface point ---*/

    const auto markerTag = config->GetMarkerAllTagBound(iMarker);

    for (size_t iMarkerMon = 0; iMarkerMon < sensGeo.size(); iMarkerMon++) {
      if (markerTag == config->GetMarkerMonitoringTagBound(iMarkerMon)) {
        AtomicAdd(sens, sensGeo[iMarkerMon]);
        break;
      }
    }
  }

  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    auto local = sensGeo;
    SU2_MPI::Allreduce(local.data(), sensGeo.data(), sensGeo.size(), MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

    totalSensGeo = 0.0;
    for (auto& x : sensGeo) {
      x = sqrt(x);
      totalSensGeo += x;
    }
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS
}

void CDiscAdjSolver::Preprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config,
                                   unsigned short iMesh, unsigned short iRKStep, unsigned short runTimeEqSystem,
                                   bool output) {
  SU2_ZONE_SCOPED

  SU2_OMP_MASTER
  config->SetGlobalParam(config->GetKindSolver(), runTimeEqSystem);
  END_SU2_OMP_MASTER

  const bool dualTime = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
                        (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND);

  if (!dualTime) return;

  SU2_OMP_FOR_STAT(omp_chunk_size)
  for (auto iPoint = 0ul; iPoint < geometry->GetnPoint(); iPoint++) {
    const auto solutionN = nodes->GetSolutionTimeN(iPoint);
    const auto solutionN1 = nodes->GetSolutionTimeN1(iPoint);

    for (auto iVar = 0u; iVar < nVar; iVar++) {
      nodes->SetDualTimeDerivative(iPoint, iVar, solutionN[iVar] + nodes->GetDualTimeDerivativeN(iPoint, iVar));
      nodes->SetDualTimeDerivativeN(iPoint, iVar, solutionN1[iVar]);
    }
  }
  END_SU2_OMP_FOR
}

void CDiscAdjSolver::LoadRestart(CGeometry** geometry, CSolver*** solver, CConfig* config, int iter, bool updateGeo) {
  SU2_ZONE_SCOPED

  /*--- Restart the solution from file information ---*/

  auto filename = config->GetSolutionAdjFileName();
  auto restartFilename = config->GetObjFuncExtension(filename);

  const bool rans = (config->GetKindTurbModel() != TurbModel::NONE);

  /*--- Skip coordinates ---*/
  unsigned short skipVars = geometry[MESH_0]->GetnDim();

  /*--- Skip flow adjoint variables ---*/
  if (kindDirectSolver == RUNTIME_TURB_SYS) {
    skipVars += nDim + 2;
  }

  if (kindDirectSolver == RUNTIME_SPECIES_SYS) {
    // Skip the number of Flow Vars and Turb Vars to get to the adjoint species vars
    skipVars += nDim + 2;
    if (rans) skipVars += solver[MESH_0][TURB_SOL]->GetnVar();
  }

  /*--- Skip flow adjoint and turbulent variables ---*/
  if (kindDirectSolver == RUNTIME_RADIATION_SYS) {
    skipVars += nDim + 2;
    if (rans) skipVars += solver[MESH_0][TURB_SOL]->GetnVar();
  }

  if (config->GetReadBinaryRestart()) {
    restartFilename = config->GetFilename(restartFilename, ".dat", iter);
    ReadSU2RestartBinary(geometry[MESH_0], config, restartFilename);
  } else {
    restartFilename = config->GetFilename(restartFilename, ".csv", iter);
    ReadSU2RestartASCII(geometry[MESH_0], config, restartFilename);
  }

  BasicLoadRestart(geometry[MESH_0], config, restartFilename, skipVars);

  /*--- Interpolate solution on coarse grids ---*/

  for (auto iMesh = 1u; iMesh <= config->GetnMGLevels(); iMesh++) {
    MultigridRestriction(*geometry[iMesh - 1], solver[iMesh - 1][ADJFLOW_SOL]->GetNodes()->GetSolution(),
                         *geometry[iMesh], solver[iMesh][ADJFLOW_SOL]->GetNodes()->GetSolution());
  }
}
