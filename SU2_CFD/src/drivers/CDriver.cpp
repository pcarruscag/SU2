/*!
 * \file CDriver.cpp
 * \brief The main subroutines for driving single or multi-zone problems.
 * \author T. Economon, H. Kline, R. Sanchez, F. Palacios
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

#include "../../include/drivers/CDriver.hpp"
#include "../../include/definition_structure.hpp"

#include "../../../Common/include/geometry/CDummyGeometry.hpp"
#include "../../../Common/include/geometry/CPhysicalGeometry.hpp"
#include "../../../Common/include/geometry/CMultiGridGeometry.hpp"

#include "../../include/solvers/CSolverFactory.hpp"
#include "../../include/solvers/CFEM_DG_EulerSolver.hpp"

#include "../../include/output/COutputFactory.hpp"
#include "../../include/output/COutput.hpp"

#include "../../../Common/include/interface_interpolation/CInterpolator.hpp"
#include "../../../Common/include/interface_interpolation/CInterpolatorFactory.hpp"

#include "../../include/interfaces/cfd/CConservativeVarsInterface.hpp"
#include "../../include/interfaces/cfd/CMixingPlaneInterface.hpp"
#include "../../include/interfaces/cfd/CSlidingInterface.hpp"
#include "../../include/interfaces/cht/CConjugateHeatInterface.hpp"
#include "../../include/interfaces/fsi/CDisplacementsInterface.hpp"
#include "../../include/interfaces/fsi/CFlowTractionInterface.hpp"
#include "../../include/interfaces/fsi/CDiscAdjFlowTractionInterface.hpp"

#include "../../include/variables/CEulerVariable.hpp"
#include "../../include/variables/CIncEulerVariable.hpp"

#include "../../include/numerics/template.hpp"
#include "../../include/numerics/radiation.hpp"
#include "../../include/numerics/flow/convection/roe.hpp"
#include "../../include/numerics/flow/convection/fds.hpp"
#include "../../include/numerics/flow/convection/fvs.hpp"
#include "../../include/numerics/flow/convection/hllc.hpp"
#include "../../include/numerics/flow/convection/ausm_slau.hpp"
#include "../../include/numerics/flow/convection/centered.hpp"
#include "../../include/numerics/flow/convection/pressure_based.hpp"
#include "../../include/numerics/flow/flow_diffusion.hpp"
#include "../../include/numerics/flow/flow_sources.hpp"
#include "../../include/numerics/NEMO/convection/roe.hpp"
#include "../../include/numerics/NEMO/convection/lax.hpp"
#include "../../include/numerics/NEMO/convection/ausm_slau.hpp"
#include "../../include/numerics/NEMO/convection/msw.hpp"
#include "../../include/numerics/NEMO/NEMO_diffusion.hpp"
#include "../../include/numerics/NEMO/NEMO_sources.hpp"
#include "../../include/numerics/continuous_adjoint/adj_convection.hpp"
#include "../../include/numerics/continuous_adjoint/adj_diffusion.hpp"
#include "../../include/numerics/continuous_adjoint/adj_sources.hpp"
#include "../../include/numerics/scalar/scalar_sources.hpp"
#include "../../include/numerics/turbulent/turb_sources.hpp"
#include "../../include/numerics/turbulent/transition/trans_sources.hpp"
#include "../../include/numerics/species/species_sources.hpp"
#include "../../include/numerics/elasticity/CFEAElasticity.hpp"
#include "../../include/numerics/elasticity/CFEALinearElasticity.hpp"
#include "../../include/numerics/elasticity/CFEANonlinearElasticity.hpp"
#include "../../include/numerics/elasticity/nonlinear_models.hpp"

#include "../../include/integration/CIntegrationFactory.hpp"

#include "../../include/iteration/CIterationFactory.hpp"

#include "../../../Common/include/parallelization/omp_structure.hpp"
#include "../../../Common/include/grid_movement/CVolumetricMovementFactory.hpp"

#include <cassert>

#include <cfenv>

CDriver::CDriver(char* confFile, unsigned short valNZone, SU2_Comm mpiCommunicator, bool dummyGeo)
    : CDriverBase(confFile, valNZone, mpiCommunicator),
      stopCalc(false),
      fsi(false),
      femSolver(false),
      dryRun(dummyGeo) {
  SU2_ZONE_SCOPED

  /*--- Start timer to track preprocessing for benchmarking. ---*/

  startTime = SU2_MPI::Wtime();

  /*--- Initialize containers with null --- */

  InitializeContainers();

  /*--- Preprocessing of the config files. ---*/

  PreprocessInput(configContainer, driverConfig);

  /*--- Retrieve dimension from mesh file ---*/

  nDim = CConfig::GetnDim(configContainer[ZONE_0]->GetMeshFileName(), configContainer[ZONE_0]->GetMeshFileFormat());

  /*--- Output preprocessing ---*/

  PreprocessOutput(configContainer, driverConfig, outputContainer, driverOutput);

  for (iZone = 0; iZone < nZone; iZone++) {
    /*--- Read the number of instances for each zone ---*/

    nInst[iZone] = configContainer[iZone]->GetnTimeInstances();

    geometryContainer[iZone] = new CGeometry**[nInst[iZone]]();
    iterationContainer[iZone] = new CIteration*[nInst[iZone]]();
    solverContainer[iZone] = new CSolver***[nInst[iZone]]();
    integrationContainer[iZone] = new CIntegration**[nInst[iZone]]();
    numericsContainer[iZone] = new CNumerics****[nInst[iZone]]();
    gridMovement[iZone] = new CVolumetricMovement*[nInst[iZone]]();

    /*--- Allocate transfer and interpolation container --- */

    interfaceContainer[iZone] = new CInterface*[nZone]();
    interpolatorContainer[iZone].resize(nZone);

    for (iInst = 0; iInst < nInst[iZone]; iInst++) {
      configContainer[iZone]->SetiInst(iInst);

      /*--- Preprocessing of the geometry for all zones. In this routine, the edge-
       based data structure is constructed, i.e. node and cell neighbors are
       identified and linked, face areas and volumes of the dual mesh cells are
       computed, and the multigrid levels are created using an agglomeration procedure. ---*/

      InitializeGeometry(configContainer[iZone], geometryContainer[iZone][iInst], dryRun);
    }
  }

  /*--- Before we proceed with the zone loop we have to compute the wall distances.
   * This computation depends on all zones at once. ---*/
  if (rank == MASTER_NODE) cout << "Computing wall distances." << endl;

  CGeometry::ComputeWallDistance(configContainer, geometryContainer);

  for (iZone = 0; iZone < nZone; iZone++) {
    for (iInst = 0; iInst < nInst[iZone]; iInst++) {
      /*--- Definition of the solver class: solver_container[#ZONES][#INSTANCES][#MG_GRIDS][#EQ_SYSTEMS].
       The solver classes are specific to a particular set of governing equations,
       and they contain the subroutines with instructions for computing each spatial
       term of the PDE, i.e. loops over the edges to compute convective and viscous
       fluxes, loops over the nodes to compute source terms, and routines for
       imposing various boundary condition type for the PDE. ---*/

      InitializeSolver(configContainer[iZone], geometryContainer[iZone][iInst], solverContainer[iZone][iInst]);

      /*--- Definition of the numerical method class:
       numerics_container[#ZONES][#INSTANCES][#MG_GRIDS][#EQ_SYSTEMS][#EQ_TERMS].
       The numerics class contains the implementation of the numerical methods for
       evaluating convective or viscous fluxes between any two nodes in the edge-based
       data structure (centered, upwind, galerkin), as well as any source terms
       (piecewise constant reconstruction) evaluated in each dual mesh volume. ---*/

      InitializeNumerics(configContainer[iZone], geometryContainer[iZone][iInst], solverContainer[iZone][iInst],
                         numericsContainer[iZone][iInst]);

      /*--- Definition of the integration class: integration_container[#ZONES][#INSTANCES][#EQ_SYSTEMS].
       The integration class orchestrates the execution of the spatial integration
       subroutines contained in the solver class (including multigrid) for computing
       the residual at each node, R(U) and then integrates the equations to a
       steady state or time-accurately. ---*/

      InitializeIntegration(configContainer[iZone], solverContainer[iZone][iInst][MESH_0],
                            integrationContainer[iZone][iInst]);

      /*--- Instantiate the type of physics iteration to be executed within each zone. For
       example, one can execute the same physics across multiple zones (mixing plane),
       different physics in different zones (fluid-structure interaction), or couple multiple
       systems tightly within a single zone by creating a new iteration class (e.g., RANS). ---*/

      PreprocessIteration(configContainer[iZone], iterationContainer[iZone][iInst]);

      /*--- Dynamic mesh processing.  ---*/

      PreprocessDynamicMesh(configContainer[iZone], geometryContainer[iZone][iInst], solverContainer[iZone][iInst],
                            iterationContainer[iZone][iInst], gridMovement[iZone][iInst], surfaceMovement[iZone]);

      /*--- Static mesh processing.  ---*/

      PreprocessStaticMesh(configContainer[iZone], geometryContainer[iZone][iInst]);
    }
  }

  /*! --- Compute the wall distance again to correctly compute the derivatives if we are running direct diff mode --- */
  if (driverConfig->GetDirectDiff() == D_DESIGN) {
    CGeometry::ComputeWallDistance(configContainer, geometryContainer);
  }

  if (configContainer[ZONE_0]->GetBoolTurbomachinery()) {
    if (rank == MASTER_NODE)
      cout << endl << "---------------------- Turbo-Vertex Preprocessing ---------------------" << endl;

    PreprocessTurboVertex(configContainer, geometryContainer, solverContainer, interfaceContainer, iterationContainer,
                          dummyGeo);
  }

  /*--- Definition of the interface and transfer conditions between different zones. ---*/

  if (nZone > 1) {
    if (rank == MASTER_NODE)
      cout << endl << "------------------- Multizone Interface Preprocessing -------------------" << endl;

    InitializeInterface(configContainer, solverContainer, geometryContainer, interfaceTypes, interfaceContainer,
                        interpolatorContainer);
  }

  if (fsi) {
    for (iZone = 0; iZone < nZone; iZone++) {
      for (iInst = 0; iInst < nInst[iZone]; iInst++) {
        RestartSolver(solverContainer[iZone][iInst], geometryContainer[iZone][iInst], configContainer[iZone], true);
      }
    }
  }

  if (configContainer[ZONE_0]->GetBoolTurbomachinery()) {
    if (rank == MASTER_NODE)
      cout << endl << "---------------------- Turbomachinery Preprocessing ---------------------" << endl;

    PreprocessTurbomachinery(configContainer, geometryContainer, solverContainer, interfaceContainer,
                             iterationContainer, dummyGeo);
  }

  PreprocessPythonInterface(configContainer, geometryContainer, solverContainer);

  /*--- Preprocessing time is reported now, but not included in the next compute portion. ---*/

  stopTime = SU2_MPI::Wtime();

  /*--- Compute/print the total time for performance benchmarking. ---*/

  usedTime = stopTime - startTime;
  usedTimePreproc = usedTime;
  usedTimeCompute = 0.0;
  usedTimeOutput = 0.0;
  iterCount = 0;
  outputCount = 0;
  mdoFs = 0.0;
  mdoFsDomain = 0.0;
  mpoints = 0.0;
  mpointsDomain = 0.0;
  for (iZone = 0; iZone < nZone; iZone++) {
    mpoints += geometryContainer[iZone][INST_0][MESH_0]->GetGlobalNPoint() / (1.0e6);
    mpointsDomain += geometryContainer[iZone][INST_0][MESH_0]->GetGlobalNPointDomain() / (1.0e6);
    mdoFs += doFsPerPoint * geometryContainer[iZone][INST_0][MESH_0]->GetGlobalNPoint() / (1.0e6);
    mdoFsDomain += doFsPerPoint * geometryContainer[iZone][INST_0][MESH_0]->GetGlobalNPointDomain() / (1.0e6);
  }

  /*--- Reset timer for compute/output performance benchmarking. ---*/

  stopTime = SU2_MPI::Wtime();

  /*--- Compute/print the total time for performance benchmarking. ---*/

  usedTime = stopTime - startTime;
  usedTimePreproc = usedTime;

  /*--- Reset timer for compute performance benchmarking. ---*/

  startTime = SU2_MPI::Wtime();
}

void CDriver::InitializeContainers() {
  SU2_ZONE_SCOPED

  /*--- Create pointers to all of the classes that may be used throughout
   the SU2_CFD code. In general, the pointers are instantiated down a
   hierarchy over all zones, multigrid levels, equation sets, and equation
   terms as described in the comments below. ---*/

  iterationContainer = nullptr;
  outputContainer = nullptr;
  integrationContainer = nullptr;
  geometryContainer = nullptr;
  solverContainer = nullptr;
  numericsContainer = nullptr;
  configContainer = nullptr;
  surfaceMovement = nullptr;
  gridMovement = nullptr;
  ffdBox = nullptr;
  interfaceContainer = nullptr;
  nInst = nullptr;

  /*--- Definition and of the containers for all possible zones. ---*/

  iterationContainer = new CIteration**[nZone]();
  solverContainer = new CSolver****[nZone]();
  integrationContainer = new CIntegration***[nZone]();
  numericsContainer = new CNumerics*****[nZone]();
  configContainer = new CConfig*[nZone]();
  geometryContainer = new CGeometry***[nZone]();
  surfaceMovement = new CSurfaceMovement*[nZone]();
  gridMovement = new CVolumetricMovement**[nZone]();
  ffdBox = new CFreeFormDefBox**[nZone]();
  interpolatorContainer.resize(nZone);
  interfaceContainer = new CInterface**[nZone]();
  interfaceTypes = new unsigned short*[nZone]();
  outputContainer = new COutput*[nZone]();
  nInst = new unsigned short[nZone]();
  driverConfig = nullptr;
  driverOutput = nullptr;

  for (iZone = 0; iZone < nZone; iZone++) {
    interfaceTypes[iZone] = new unsigned short[nZone];
    nInst[iZone] = 1;
  }
}

void CDriver::Finalize() {
  SU2_ZONE_SCOPED

  const bool wrtPerf = configContainer[ZONE_0]->GetWrtPerformance();

  /*--- Output some information to the console. ---*/

  if (rank == MASTER_NODE) {
    /*--- Print out the number of non-physical points and reconstructions ---*/

    if (configContainer[ZONE_0]->GetNonphysicalPoints() > 0)
      cout << "Warning: there are " << configContainer[ZONE_0]->GetNonphysicalPoints()
           << " non-physical points in the solution." << endl;
    if (configContainer[ZONE_0]->GetNonphysicalReconstr() > 0)
      cout << "Warning: " << configContainer[ZONE_0]->GetNonphysicalReconstr()
           << " reconstructed states for upwinding are non-physical." << endl;
  }

  if (rank == MASTER_NODE)
    cout << "\n--------------------------- Finalizing Solver ---------------------------" << endl;

  for (iZone = 0; iZone < nZone; iZone++) {
    for (iInst = 0; iInst < nInst[iZone]; iInst++) {
      FinalizeNumerics(numericsContainer[iZone], solverContainer[iZone][iInst], geometryContainer[iZone][iInst],
                       configContainer[iZone], iInst);
    }
    delete[] numericsContainer[iZone];
  }
  delete[] numericsContainer;
  if (rank == MASTER_NODE) cout << "Deleted CNumerics container." << endl;

  for (iZone = 0; iZone < nZone; iZone++) {
    for (iInst = 0; iInst < nInst[iZone]; iInst++) {
      FinalizeIntegration(integrationContainer[iZone], geometryContainer[iZone][iInst], configContainer[iZone], iInst);
    }
    delete[] integrationContainer[iZone];
  }
  delete[] integrationContainer;
  if (rank == MASTER_NODE) cout << "Deleted CIntegration container." << endl;

  for (iZone = 0; iZone < nZone; iZone++) {
    for (iInst = 0; iInst < nInst[iZone]; iInst++) {
      FinalizeSolver(solverContainer[iZone], geometryContainer[iZone][iInst], configContainer[iZone], iInst);
    }
    delete[] solverContainer[iZone];
  }
  delete[] solverContainer;
  if (rank == MASTER_NODE) cout << "Deleted CSolver container." << endl;

  for (iZone = 0; iZone < nZone; iZone++) {
    for (iInst = 0; iInst < nInst[iZone]; iInst++) delete iterationContainer[iZone][iInst];
    delete[] iterationContainer[iZone];
  }
  delete[] iterationContainer;
  if (rank == MASTER_NODE) cout << "Deleted CIteration container." << endl;

  if (interfaceContainer != nullptr) {
    for (iZone = 0; iZone < nZone; iZone++) {
      if (interfaceContainer[iZone] != nullptr) {
        for (unsigned short jZone = 0; jZone < nZone; jZone++) delete interfaceContainer[iZone][jZone];
        delete[] interfaceContainer[iZone];
      }
    }
    delete[] interfaceContainer;
    if (rank == MASTER_NODE) cout << "Deleted CInterface container." << endl;

    if (interfaceTypes != nullptr) {
      for (iZone = 0; iZone < nZone; iZone++) delete[] interfaceTypes[iZone];
      delete[] interfaceTypes;
    }
  }

  for (iZone = 0; iZone < nZone; iZone++) {
    if (geometryContainer[iZone] != nullptr) {
      for (iInst = 0; iInst < nInst[iZone]; iInst++) {
        for (unsigned short iMGlevel = 0; iMGlevel < configContainer[iZone]->GetnMGLevels() + 1; iMGlevel++)
          delete geometryContainer[iZone][iInst][iMGlevel];
        delete[] geometryContainer[iZone][iInst];
      }
      delete[] geometryContainer[iZone];
    }
  }
  delete[] geometryContainer;
  if (rank == MASTER_NODE) cout << "Deleted CGeometry container." << endl;

  for (iZone = 0; iZone < nZone; iZone++) {
    delete[] ffdBox[iZone];
  }
  delete[] ffdBox;
  if (rank == MASTER_NODE) cout << "Deleted CFreeFormDefBox class." << endl;

  for (iZone = 0; iZone < nZone; iZone++) {
    delete surfaceMovement[iZone];
  }
  delete[] surfaceMovement;
  if (rank == MASTER_NODE) cout << "Deleted CSurfaceMovement class." << endl;

  for (iZone = 0; iZone < nZone; iZone++) {
    for (iInst = 0; iInst < nInst[iZone]; iInst++) delete gridMovement[iZone][iInst];
    delete[] gridMovement[iZone];
  }
  delete[] gridMovement;
  if (rank == MASTER_NODE) cout << "Deleted CVolumetricMovement class." << endl;

  /*--- Output profiling information ---*/
  configContainer[ZONE_0]->GEMMProfilingCSV();

  /*--- Deallocate config container ---*/
  if (configContainer != nullptr) {
    for (iZone = 0; iZone < nZone; iZone++) delete configContainer[iZone];
    delete[] configContainer;
  }
  delete driverConfig;
  if (rank == MASTER_NODE) cout << "Deleted CConfig container." << endl;

  delete[] nInst;
  if (rank == MASTER_NODE) cout << "Deleted nInst container." << endl;

  /*--- Deallocate output container ---*/

  if (outputContainer != nullptr) {
    for (iZone = 0; iZone < nZone; iZone++) delete outputContainer[iZone];
    delete[] outputContainer;
  }

  delete driverOutput;

  if (rank == MASTER_NODE) cout << "Deleted COutput class." << endl;

  if (rank == MASTER_NODE) cout << "-------------------------------------------------------------------------" << endl;

  /*--- Stop the timer and output the final performance summary. ---*/

  stopTime = SU2_MPI::Wtime();

  usedTime = stopTime - startTime;
  usedTimeCompute += usedTime;

  if ((rank == MASTER_NODE) && (wrtPerf)) {
    su2double totalTime = usedTimePreproc + usedTimeCompute + usedTimeOutput;
    cout.precision(6);
    cout << endl << endl << "-------------------------- Performance Summary --------------------------" << endl;
    cout << "Simulation totals:" << endl;
    cout << setw(25) << "Wall-clock time (hrs):" << setw(12) << (totalTime) / (60.0 * 60.0) << " | ";
    cout << setw(20) << "Core-hrs:" << setw(12) << size * totalTime / (60.0 * 60.0) << endl;
    cout << setw(25) << "Cores:" << setw(12) << size << " | ";
    cout << setw(20) << "DOFs/point:" << setw(12) << doFsPerPoint << endl;
    cout << setw(25) << "Points/core:" << setw(12) << 1.0e6 * mpointsDomain / size << " | ";
    cout << setw(20) << "Ghost points/core:" << setw(12) << 1.0e6 * (mpoints - mpointsDomain) / size << endl;
    cout << setw(25) << "Ghost/Owned Point Ratio:" << setw(12) << (mpoints - mpointsDomain) / mpointsDomain << " | "
         << endl;
    cout << endl;
    cout << "Preprocessing phase:" << endl;
    cout << setw(25) << "Preproc. Time (s):" << setw(12) << usedTimePreproc << " | ";
    cout << setw(20) << "Preproc. Time (%):" << setw(12) << ((usedTimePreproc * 100.0) / (totalTime)) << endl;
    cout << endl;
    cout << "Compute phase:" << endl;
    cout << setw(25) << "Compute Time (s):" << setw(12) << usedTimeCompute << " | ";
    cout << setw(20) << "Compute Time (%):" << setw(12) << ((usedTimeCompute * 100.0) / (totalTime)) << endl;
    cout << setw(25) << "Iteration count:" << setw(12) << iterCount << " | ";
    if (iterCount != 0) {
      cout << setw(20) << "Avg. s/iter:" << setw(12) << usedTimeCompute / iterCount << endl;
      cout << setw(25) << "Core-s/iter/Mpoints:" << setw(12) << size * usedTimeCompute / iterCount / mpoints << " | ";
      cout << setw(20) << "Mpoints/s:" << setw(12) << mpoints * iterCount / usedTimeCompute << endl;
    } else
      cout << endl;
    cout << endl;
    cout << "Output phase:" << endl;
    cout << setw(25) << "Output Time (s):" << setw(12) << usedTimeOutput << " | ";
    cout << setw(20) << "Output Time (%):" << setw(12) << ((usedTimeOutput * 100.0) / (totalTime)) << endl;
    cout << setw(25) << "Output count:" << setw(12) << outputCount << " | ";
    if (outputCount != 0) {
      cout << setw(20) << "Avg. s/output:" << setw(12) << usedTimeOutput / outputCount << endl;
      if (bandwidthSum > 0) {
        cout << setw(25) << "Restart Aggr. BW (MB/s):" << setw(12) << bandwidthSum / outputCount << " | ";
        cout << setw(20) << "MB/s/core:" << setw(12) << bandwidthSum / outputCount / size << endl;
      }
    } else
      cout << endl;
    cout << "-------------------------------------------------------------------------" << endl;
    cout << endl;
  }

  /*--- Exit the solver cleanly ---*/

  if (rank == MASTER_NODE)
    cout << endl << "------------------------- Exit Success (SU2_CFD) ------------------------" << endl << endl;
}

void CDriver::PreprocessInput(CConfig**& config, CConfig*& valDriverConfig) {
  SU2_ZONE_SCOPED

  char zoneFileName[MAX_STRING_SIZE];

  /*--- Initialize the configuration of the driver ---*/

  valDriverConfig = new CConfig(configFileName, Su2Component::SU2_CFD, false);

  for (iZone = 0; iZone < nZone; iZone++) {
    if (rank == MASTER_NODE) {
      cout << endl << "Parsing config file for zone " << iZone << endl;
    }
    /*--- Definition of the configuration option class for all zones. In this
     constructor, the input configuration file is parsed and all options are
     read and stored. ---*/

    if (valDriverConfig->GetnConfigFiles() > 0) {
      strcpy(zoneFileName, valDriverConfig->GetConfigFilename(iZone).c_str());
      config[iZone] = new CConfig(valDriverConfig, zoneFileName, Su2Component::SU2_CFD, iZone, nZone, true);
    } else {
      config[iZone] = new CConfig(valDriverConfig, configFileName, Su2Component::SU2_CFD, iZone, nZone, true);
    }

    /*--- Set the MPI communicator ---*/

    config[iZone]->SetMPICommunicator(SU2_MPI::GetComm());
  }

  /*--- Set the multizone part of the problem. ---*/
  if (valDriverConfig->GetMultizoneProblem()) {
    for (iZone = 0; iZone < nZone; iZone++) {
      /*--- Set the interface markers for multizone ---*/
      configContainer[iZone]->SetMultizone(valDriverConfig, configContainer);
    }
  }

  /*--- Keep a reference to the main (ZONE 0) config. ---*/

  mainConfig = configContainer[ZONE_0];

  /*--- Determine whether or not the FEM solver is used, which decides the type of
   *    geometry classes that are instantiated. Only adapted for single-zone problems ---*/

  femSolver = configContainer[ZONE_0]->GetFEMSolver();

  fsi = configContainer[ZONE_0]->GetFSISimulation();
}

void CDriver::InitializeGeometry(CConfig* config, CGeometry**& geometry, bool dummy) {
  SU2_ZONE_SCOPED

  if (!dummy) {
    if (rank == MASTER_NODE)
      cout << endl
           << "------------------- Geometry Preprocessing ( Zone " << config->GetiZone() << " ) -------------------"
           << endl;

    if (femSolver) {
      switch (config->GetKindFEMFlow()) {
        case DG: {
          InitializeGeometryDGFEM(config, geometry);
          break;
        }
      }
    } else {
      InitializeGeometryFVM(config, geometry);
    }
  } else {
    if (rank == MASTER_NODE)
      cout << endl << "-------------------------- Using Dummy Geometry -------------------------" << endl;

    unsigned short iMGlevel;

    geometry = new CGeometry*[config->GetnMGLevels() + 1]();

    if (!femSolver) {
      for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
        geometry[iMGlevel] = new CDummyGeometry(config);
      }
    } else {
      geometry[MESH_0] = new CDummyMeshFEMDG(config);
    }

    nDim = geometry[MESH_0]->GetnDim();
  }

  /*--- Computation of positive surface area in the z-plane which is used for
     the calculation of force coefficient (non-dimensionalization). ---*/

  geometry[MESH_0]->SetPositiveZArea(config);

  /*--- Set the actuator disk boundary conditions, if necessary. ---*/

  for (iMesh = 0; iMesh <= config->GetnMGLevels(); iMesh++) {
    geometry[iMesh]->MatchActuatorDisk(config);
  }

  /*--- If we have any periodic markers in this calculation, we must
       match the periodic points found on both sides of the periodic BC.
       Note that the current implementation requires a 1-to-1 matching of
       periodic points on the pair of periodic faces after the translation
       or rotation is taken into account. ---*/

  if ((config->GetnMarkerPeriodic() != 0) && !femSolver) {
    for (iMesh = 0; iMesh <= config->GetnMGLevels(); iMesh++) {
      /*--- Note that we loop over pairs of periodic markers individually
           so that repeated nodes on adjacent periodic faces are properly
           accounted for in multiple places. ---*/

      for (unsigned short iPeriodic = 1; iPeriodic <= config->GetnMarkerPeriodic() / 2; iPeriodic++) {
        geometry[iMesh]->MatchPeriodic(config, iPeriodic);
      }

      /*--- For Streamwise Periodic flow, find a unique reference node on the dedicated inlet marker. ---*/
      if (config->GetKindStreamwisePeriodic() != EnumStreamwisePeriodic::NONE)
        geometry[iMesh]->FindUniqueNodePeriodicBound(config);

      /*--- Initialize the communication framework for the periodic BCs. ---*/
      geometry[iMesh]->PreprocessPeriodicComms(geometry[iMesh], config);
    }
  }

  /*--- If activated by the compile directive, perform a partition analysis. ---*/
#if PARTITION
  if (!dummy) {
    if (fem_solver)
      Partition_Analysis_FEM(geometry[MESH_0], config);
    else
      Partition_Analysis(geometry[MESH_0], config);
  }
#endif

  /*--- Keep a reference to the main (ZONE_0, INST_0, MESH_0) geometry. ---*/

  mainGeometry = geometryContainer[ZONE_0][INST_0][MESH_0];
}

void CDriver::InitializeGeometryFVM(CConfig* config, CGeometry**& geometry) {
  SU2_ZONE_SCOPED

  unsigned short iZone = config->GetiZone(), iMGlevel;
  unsigned short requestedMGlevels = config->GetnMGLevels();
  const bool fea = config->GetStructuralProblem();

  /*--- Definition of the geometry class to store the primal grid in the partitioning process.
   *    All ranks process the grid and call ParMETIS for partitioning ---*/

  CGeometry* geometryAux = new CPhysicalGeometry(config, iZone, nZone);

  /*--- Set the dimension --- */

  nDim = geometryAux->GetnDim();

  /*--- Color the initial grid and set the send-receive domains (ParMETIS) ---*/

  geometryAux->SetColorGridParallel(config);

  /*--- Allocate the memory of the current domain, and divide the grid
     between the ranks. ---*/

  geometry = new CGeometry*[config->GetnMGLevels() + 1]();

  /*--- Build the grid data structures using the ParMETIS coloring. ---*/

  geometry[MESH_0] = new CPhysicalGeometry(geometryAux, config);

  /*--- Deallocate the memory of geometryAux and solver_aux ---*/

  delete geometryAux;

  /*--- Add the Send/Receive boundaries ---*/
  geometry[MESH_0]->SetSendReceive(config);

  /*--- Add the Send/Receive boundaries ---*/
  geometry[MESH_0]->SetBoundaries(config);

  /*--- Compute elements surrounding points, points surrounding points ---*/

  if (rank == MASTER_NODE) cout << "Setting point connectivity." << endl;
  geometry[MESH_0]->SetPointConnectivity();

  /*--- Renumbering points using Reverse Cuthill McKee ordering ---*/

  if (rank == MASTER_NODE) cout << "Renumbering points (Reverse Cuthill McKee Ordering)." << endl;
  geometry[MESH_0]->SetRCMOrdering(config);

  /*--- recompute elements surrounding points, points surrounding points ---*/

  if (rank == MASTER_NODE) cout << "Recomputing point connectivity." << endl;
  geometry[MESH_0]->SetPointConnectivity();

  /*--- Compute elements surrounding elements ---*/

  if (rank == MASTER_NODE) cout << "Setting element connectivity." << endl;
  geometry[MESH_0]->SetElementConnectivity();

  /*--- Check the orientation before computing geometrical quantities ---*/

  geometry[MESH_0]->SetBoundVolume();
  if (config->GetReorientElements()) {
    if (rank == MASTER_NODE) cout << "Checking the numerical grid orientation." << endl;
    geometry[MESH_0]->CheckIntElemOrientation(config);
    geometry[MESH_0]->CheckBoundElemOrientation(config);
  }

  /*--- Create the edge structure ---*/

  if (rank == MASTER_NODE) cout << "Identifying edges and vertices." << endl;
  geometry[MESH_0]->SetEdges();
  geometry[MESH_0]->SetVertex(config);

  /*--- Create the control volume structures ---*/

  if (rank == MASTER_NODE) cout << "Setting the control volume structure." << endl;
  SU2_OMP_PARALLEL {
    geometry[MESH_0]->SetControlVolume(config, ALLOCATE);
    geometry[MESH_0]->SetBoundControlVolume(config, ALLOCATE);
  }
  END_SU2_OMP_PARALLEL

  /*--- Visualize a dual control volume if requested ---*/

  if ((config->GetVisualizeCV() >= 0) && (config->GetVisualizeCV() < (long)geometry[MESH_0]->GetGlobalNPointDomain()))
    geometry[MESH_0]->VisualizeControlVolume(config);

  /*--- Identify closest normal neighbor ---*/

  if (rank == MASTER_NODE) cout << "Searching for the closest normal neighbors to the surfaces." << endl;
  geometry[MESH_0]->FindNormalNeighbor(config);

  /*--- Store the global to local mapping. ---*/

  if (rank == MASTER_NODE) cout << "Storing a mapping from global to local point index." << endl;
  geometry[MESH_0]->SetGlobalToLocalPoint();

  /*--- Compute the surface curvature ---*/

  if (!fea) {
    if (rank == MASTER_NODE) cout << "Compute the surface curvature." << endl;
    geometry[MESH_0]->ComputeSurfCurvature(config);
  }

  /*--- Compute the global surface areas for all markers. ---*/

  geometry[MESH_0]->ComputeSurfaceAreaCfgFile(config);

  /*--- Compute mesh quality statistics on the fine grid. ---*/

  if (!fea) {
    if (rank == MASTER_NODE) cout << "Computing mesh quality statistics for the dual control volumes." << endl;
    geometry[MESH_0]->ComputeMeshQualityStatistics(config);
  }

  geometry[MESH_0]->SetMGLevel(MESH_0);
  if ((config->GetnMGLevels() != 0) && (rank == MASTER_NODE))
    cout << "Setting the multigrid structure. NMG=" << config->GetnMGLevels() << endl;

  /*--- Loop over all the new grid ---*/

  /*--- Per level summaries, held back so they do not interleave with the multigrid table. ---*/
  string levelReports;
  string volRatioReport;

  /*--- Smallest and largest CV volume on a level and their ratio, reduced over the ranks. A
   *    diagnostic ratio is not an AD quantity, so it crosses as a passive type. ---*/
  using CPassiveMPI = SelectMPIWrapper<passivedouble>::W;
  auto volumeRange = [](const CGeometry* grid) {
    passivedouble vmin = std::numeric_limits<passivedouble>::max(), vmax = 0.0;
    for (auto iPoint = 0ul; iPoint < grid->GetnPointDomain(); iPoint++) {
      const passivedouble vol = SU2_TYPE::GetValue(grid->nodes->GetVolume(iPoint));
      vmin = std::min(vmin, vol);
      vmax = std::max(vmax, vol);
    }
    std::array<passivedouble, 3> range{};
    CPassiveMPI::Allreduce(&vmin, range.data(), 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());
    CPassiveMPI::Allreduce(&vmax, range.data() + 1, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
    range[2] = range[1] / std::max(std::numeric_limits<passivedouble>::min(), range[0]);
    return range;
  };

  /*--- Agglomeration should not spread the CV volumes far wider than the fine grid already does.
   *    An absolute limit cannot tell a coarsened mesh from a badly stretched input one. ---*/
  constexpr passivedouble volRatioGrowthWarn = 10.0;
  const passivedouble fineVolRatio = volumeRange(geometry[MESH_0])[2];
  if ((rank == MASTER_NODE) && (config->GetnMGLevels() > 0)) {
    stringstream ss;
    ss << "  MG level 0 CV volume ratio " << fineVolRatio << ", the baseline the levels below are judged against\n";
    volRatioReport += ss.str();
  }

  for (iMGlevel = 1; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
    /*--- Create main agglomeration structure ---*/

    auto* coarseGrid = new CMultiGridGeometry(geometry[iMGlevel - 1], config, iMGlevel);
    geometry[iMGlevel] = coarseGrid;

    /*--- Protect against the situation that we were not able to complete
       the agglomeration for this level, i.e., there weren't enough points.
       Check immediately so the expensive post-construction steps are skipped. ---*/

    if (config->GetnMGLevels() != requestedMGlevels) {
      delete geometry[iMGlevel];
      geometry[iMGlevel] = nullptr;
      break;
    }
    levelReports += coarseGrid->GetLevelReport();

    /*--- Compute points surrounding points. ---*/

    geometry[iMGlevel]->SetPointConnectivity(geometry[iMGlevel - 1]);

    /*--- Create the edge structure ---*/

    geometry[iMGlevel]->SetEdges();
    geometry[iMGlevel]->SetVertex(geometry[iMGlevel - 1], config);

    /*--- Create the control volume structures ---*/

    geometry[iMGlevel]->SetControlVolume(geometry[iMGlevel - 1], ALLOCATE);

    /*--- Every rank reaches the reduction inside volumeRange. ---*/
    {
      const auto range = volumeRange(geometry[iMGlevel]);

      if (rank == MASTER_NODE) {
        stringstream ss;
        ss << "  MG level " << iMGlevel << " CV volume: min " << range[0] << ", max " << range[1] << ", ratio "
           << range[2] << "\n";
        if (range[2] > volRatioGrowthWarn * fineVolRatio)
          ss << "  WARNING: MG level " << iMGlevel << " spreads CV volumes " << range[2] / fineVolRatio
             << " times wider than the fine grid does.\n";
        volRatioReport += ss.str();
      }
    }

    geometry[iMGlevel]->SetBoundControlVolume(geometry[iMGlevel - 1], config, ALLOCATE);

    geometry[iMGlevel]->SetCoord(geometry[iMGlevel - 1]);

    /*--- Find closest, most normal, neighbor to a surface point ---*/

    geometry[iMGlevel]->FindNormalNeighbor(config);

    /*--- Store our multigrid index. ---*/

    geometry[iMGlevel]->SetMGLevel(iMGlevel);
  }

  if (rank == MASTER_NODE) cout << levelReports << volRatioReport;

  /*--- MG_MIN_MESHSIZE is a floor on the whole level, so the hierarchy does not vary with rank
   *    count. ---*/
  if ((rank == MASTER_NODE) && (requestedMGlevels > 0)) {
    if (config->GetnMGLevels() == 0)
      cout << "\nWARNING: no multigrid levels used, lower MG_MIN_MESHSIZE if you want multigrid.\n" << endl;
    else
      cout << config->GetnMGLevels() << " multigrid levels used, maximum allowed is " << requestedMGlevels
           << ". Change MGLEVEL or MG_MIN_MESHSIZE to use a different number." << endl;
  }

  if (config->GetWrtMultiGrid()) geometry[MESH_0]->ColorMGLevels(config->GetnMGLevels(), geometry);

  /*--- For unsteady simulations, initialize the grid volumes
   and coordinates for previous solutions. Loop over all zones/grids ---*/

  if ((config->GetTimeMarching() != TimeMarching::STEADY) && config->GetDynamicGrid()) {
    for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
      /*--- Update cell volume ---*/
      geometry[iMGlevel]->nodes->SetVolumeN();
      geometry[iMGlevel]->nodes->SetVolumeNM1();

      if (config->GetGridMovement()) {
        /*--- Update point coordinates ---*/
        geometry[iMGlevel]->nodes->SetCoordN();
        geometry[iMGlevel]->nodes->SetCoordN1();
      }
    }
  }

  /*--- Create the data structure for MPI point-to-point communications. ---*/

  for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
    geometry[iMGlevel]->PreprocessP2PComms(geometry[iMGlevel], config);

  /*--- Perform a few preprocessing routines and communications. ---*/

  for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
    /*--- Compute the max length. ---*/

    if (!fea) {
      if ((rank == MASTER_NODE) && (iMGlevel == MESH_0)) cout << "Finding max control volume width." << endl;
      geometry[iMGlevel]->SetMaxLength(config);
    }

    /*--- Communicate the number of neighbors. This is needed for
         some centered schemes and for multigrid in parallel. ---*/

    if ((rank == MASTER_NODE) && (size > SINGLE_NODE) && (iMGlevel == MESH_0))
      cout << "Communicating number of neighbors." << endl;
    geometry[iMGlevel]->InitiateComms(geometry[iMGlevel], config, MpiQuantities::NEIGHBORS);
    geometry[iMGlevel]->CompleteComms(geometry[iMGlevel], config, MpiQuantities::NEIGHBORS);
  }
}

void CDriver::InitializeGeometryDGFEM(CConfig* config, CGeometry**& geometry) {
  SU2_ZONE_SCOPED

  /*--- Definition of the geometry class to store the primal grid in the partitioning process. ---*/
  /*--- All ranks process the grid and call ParMETIS for partitioning ---*/

  CGeometry* geometryAux = new CPhysicalGeometry(config, iZone, nZone);

  /*--- Set the dimension --- */

  nDim = geometryAux->GetnDim();

  /*--- For the FEM solver with time-accurate local time-stepping, use
       a dummy solver class to retrieve the initial flow state. ---*/

  CSolver* solverAux = new CFEMDGEulerSolver(config, nDim, MESH_0);

  /*--- Color the initial grid and set the send-receive domains (ParMETIS) ---*/

  geometryAux->SetColorFEMGridParallel(config);

  /*--- Allocate the memory of the current domain, and divide the grid
     between the ranks. ---*/

  geometry = new CGeometry*[config->GetnMGLevels() + 1]();

  geometry[MESH_0] = new CMeshFEMDG(geometryAux, config);

  /*--- Deallocate the memory of geometryAux and solverAux ---*/

  delete geometryAux;
  delete solverAux;

  /*--- Add the Send/Receive boundaries ---*/
  geometry[MESH_0]->SetSendReceive(config);

  /*--- Add the Send/Receive boundaries ---*/
  geometry[MESH_0]->SetBoundaries(config);

  /*--- Carry out a dynamic cast to CMeshFEM_DG, such that it is not needed to
       define all virtual functions in the base class CGeometry. ---*/
  auto* dgMesh = dynamic_cast<CMeshFEMDG*>(geometry[MESH_0]);

  /*--- Determine the standard elements for the volume elements. ---*/
  if (rank == MASTER_NODE) cout << "Creating standard volume elements." << endl;
  dgMesh->CreateStandardVolumeElements(config);

  /*--- Create the face information needed to compute the contour integral
       for the elements in the Discontinuous Galerkin formulation. ---*/
  if (rank == MASTER_NODE) cout << "Creating face information." << endl;
  dgMesh->CreateFaces(config);

  /*--- Compute the metric terms of the volume elements. ---*/
  if (rank == MASTER_NODE) cout << "Computing metric terms volume elements." << endl;
  dgMesh->MetricTermsVolumeElements(config);

  /*--- Compute the metric terms of the surface elements. ---*/
  if (rank == MASTER_NODE) cout << "Computing metric terms surface elements." << endl;
  dgMesh->MetricTermsSurfaceElements(config);

  /*--- Compute a length scale of the volume elements. ---*/
  if (rank == MASTER_NODE) cout << "Computing length scale volume elements." << endl;
  dgMesh->LengthScaleVolumeElements();

  /*--- Compute the coordinates of the integration points. ---*/
  if (rank == MASTER_NODE) cout << "Computing coordinates of the integration points." << endl;
  dgMesh->CoordinatesIntegrationPoints();

  /*--- Compute the coordinates of the location of the solution DOFs. This is different
            from the grid points when a different polynomial degree is used to represent the
            geometry and solution. ---*/
  if (rank == MASTER_NODE) cout << "Computing coordinates of the solution DOFs." << endl;
  dgMesh->CoordinatesSolDOFs();

  /*--- Perform the preprocessing tasks when wall functions are used. ---*/
  if (rank == MASTER_NODE) cout << "Preprocessing for the wall functions. " << endl;
  dgMesh->WallFunctionPreprocessing(config);

  /*--- Store the global to local mapping. ---*/
  if (rank == MASTER_NODE) cout << "Storing a mapping from global to local DOF index." << endl;
  geometry[MESH_0]->SetGlobalToLocalPoint();

  /*--- Loop to create the coarser grid levels. ---*/

  for (unsigned short iMGlevel = 1; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
    SU2_MPI::Error("InitializeGeometryDGFEM: Coarse grid levels not implemented yet.", CURRENT_FUNCTION);
  }
}

void CDriver::InitializeSolver(CConfig* config, CGeometry** geometry, CSolver***& solver) {
  SU2_ZONE_SCOPED

  MainSolver kindSolver = config->GetKindSolver();

  if (rank == MASTER_NODE)
    cout << endl
         << "-------------------- Solver Preprocessing ( Zone " << config->GetiZone() << " ) --------------------"
         << endl;

  solver = new CSolver**[config->GetnMGLevels() + 1]();

  for (iMesh = 0; iMesh <= config->GetnMGLevels(); iMesh++) {
    solver[iMesh] = CSolverFactory::CreateSolverContainer(kindSolver, config, geometry[iMesh], iMesh);
  }

  /*--- Count the number of DOFs per solution point. ---*/

  doFsPerPoint = 0;

  for (unsigned int iSol = 0; iSol < MAX_SOLS; iSol++)
    if (solver[MESH_0][iSol]) doFsPerPoint += solver[MESH_0][iSol]->GetnVar();

  /*--- Restart solvers, for FSI the geometry cannot be updated because the interpolation classes
   * should always use the undeformed mesh (otherwise the results would not be repeatable). ---*/

  if (!fsi) RestartSolver(solver, geometry, config, true);

  /*--- Set up any necessary inlet profiles ---*/

  PreprocessInlet(solver, geometry, config);
}

void CDriver::PreprocessInlet(CSolver*** solver, CGeometry** geometry, CConfig* config) const {
  SU2_ZONE_SCOPED

  /*--- Adjust iteration number for unsteady restarts. ---*/

  const bool adjoint = config->GetDiscreteAdjoint() || config->GetContinuousAdjoint();

  int valIter = 0;

  if (config->GetTimeDomain()) {
    valIter = adjoint ? config->GetUnstAdjointIter() : config->GetRestartIter();
    valIter -= 1;
    if (!adjoint && config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND) valIter -= 1;
    if (!adjoint && !config->GetRestart()) valIter = 0;
  }

  /*--- Load inlet profile files for any of the active solver containers.
   Note that these routines fill the fine grid data structures for the markers
   and restrict values down to all coarser MG levels. ---*/

  if (config->GetInletProfileFromFile()) {
    /*--- Use LoadInletProfile() routines for the particular solver. ---*/

    if (rank == MASTER_NODE) {
      cout << "\nReading inlet profile from file: " << config->GetInletFileName() << endl;
    }

    for (const auto markerType : {INLET_FLOW, SUPERSONIC_INLET}) {
      if (solver[MESH_0][FLOW_SOL]) {
        solver[MESH_0][FLOW_SOL]->LoadInletProfile(geometry, solver, config, valIter, FLOW_SOL, markerType);
      }
      if (solver[MESH_0][TURB_SOL]) {
        solver[MESH_0][TURB_SOL]->LoadInletProfile(geometry, solver, config, valIter, TURB_SOL, markerType);
      }
      if (solver[MESH_0][SPECIES_SOL]) {
        solver[MESH_0][SPECIES_SOL]->LoadInletProfile(geometry, solver, config, valIter, SPECIES_SOL, markerType);
      }
    }

    /*--- Exit if profiles were requested for a solver that is not available. ---*/

    if (!config->GetFluidProblem()) {
      SU2_MPI::Error(
          "Inlet profile specification via file (C++) has not been \n"
          "implemented yet for this solver.\n"
          "Please set SPECIFIED_INLET_PROFILE= NO and try again.",
          CURRENT_FUNCTION);
    }

  } else {
    /*--- Uniform inlets or python-customized inlets ---*/

    /* --- Initialize quantities for inlet boundary
     * This routine does not check if the python wrapper is being used to
     * set custom boundary conditions.  This is intentional; the
     * default values for python custom BCs are initialized with the default
     * values specified in the config (avoiding non physical values) --- */

    for (unsigned short iMesh = 0; iMesh <= config->GetnMGLevels(); iMesh++) {
      for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
        if (solver[iMesh][FLOW_SOL]) solver[iMesh][FLOW_SOL]->SetUniformInlet(config, iMarker);
        if (solver[iMesh][TURB_SOL]) solver[iMesh][TURB_SOL]->SetUniformInlet(config, iMarker);
        if (solver[iMesh][TRANS_SOL]) solver[iMesh][TRANS_SOL]->SetUniformInlet(config, iMarker);
        if (solver[iMesh][SPECIES_SOL]) solver[iMesh][SPECIES_SOL]->SetUniformInlet(config, iMarker);
      }
    }
  }
}

void CDriver::RestartSolver(CSolver*** solver, CGeometry** geometry, CConfig* config, bool updateGeo) {
  /*--- Check for restarts and use the LoadRestart() routines. ---*/

  const bool restart = config->GetRestart();
  const bool restartFlow = config->GetRestartFlow();

  /*--- Adjust iteration number for unsteady restarts. ---*/

  int valIter = 0;

  const bool adjoint = (config->GetDiscreteAdjoint() || config->GetContinuousAdjoint());
  const bool timeDomain = config->GetTimeDomain();
  const bool dtStep2nd = (config->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND) &&
                         !config->GetStructuralProblem() && !config->GetFEMSolver() && !adjoint && timeDomain;

  if (timeDomain) {
    if (adjoint)
      valIter = config->GetUnstAdjointIter() - 1;
    else
      valIter = config->GetRestartIter() - 1 - dtStep2nd;
  }

  /*--- Restart direct solvers. ---*/

  if (restart || restartFlow) {
    for (auto iSol = 0u; iSol < MAX_SOLS; ++iSol) {
      auto sol = solver[MESH_0][iSol];
      if (sol && !sol->GetAdjoint()) {
        /*--- Note that the mesh solver always loads the most recent file (and not -2). ---*/
        SU2_OMP_PARALLEL_(if (sol->GetHasHybridParallel()))
        sol->LoadRestart(geometry, solver, config, valIter + (iSol == MESH_SOL && dtStep2nd), updateGeo);
        END_SU2_OMP_PARALLEL
      }
    }
  }

  /*--- Restart adjoint solvers. ---*/

  if (restart) {
    if ((config->GetKindSolver() == MainSolver::TEMPLATE_SOLVER) ||
        (config->GetKindSolver() == MainSolver::ADJ_RANS && !config->GetFrozenViscCont())) {
      SU2_MPI::Error(
          "A restart capability has not been implemented yet for this solver.\n"
          "Please set RESTART_SOL= NO and try again.",
          CURRENT_FUNCTION);
    }

    for (auto iSol = 0u; iSol < MAX_SOLS; ++iSol) {
      auto sol = solver[MESH_0][iSol];
      if (sol && sol->GetAdjoint()) sol->LoadRestart(geometry, solver, config, valIter, updateGeo);
    }
  }
}

void CDriver::FinalizeSolver(CSolver**** solver, CGeometry** geometry, CConfig* config, unsigned short valIInst) {
  for (int iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
    for (unsigned int iSol = 0; iSol < MAX_SOLS; iSol++) {
      delete solver[valIInst][iMGlevel][iSol];
    }
    delete[] solver[valIInst][iMGlevel];
  }
  delete[] solver[valIInst];

  CSolverFactory::ClearSolverMeta();
}

void CDriver::InitializeIntegration(CConfig* config, CSolver** solver, CIntegration**& integration) const {
  SU2_ZONE_SCOPED

  if (rank == MASTER_NODE)
    cout << endl
         << "----------------- Integration Preprocessing ( Zone " << config->GetiZone() << " ) ------------------"
         << endl;

  MainSolver kindMainSolver = config->GetKindSolver();

  integration = CIntegrationFactory::CreateIntegrationContainer(kindMainSolver, solver);
}

void CDriver::FinalizeIntegration(CIntegration*** integration, CGeometry** geometry, CConfig* config,
                                  unsigned short valIInst) {
  SU2_ZONE_SCOPED

  for (unsigned int iSol = 0; iSol < MAX_SOLS; iSol++) {
    delete integration[valIInst][iSol];
  }

  delete[] integration[valIInst];
}

template <class Indices>
void CDriver::InstantiateTurbulentNumerics(unsigned short nVarTurb, int offset, const CConfig* config,
                                           const CSolver* turbSolver, CNumerics****& numerics) const {
  const int sourceFirstTerm = SOURCE_FIRST_TERM + offset;
  const int sourceSecondTerm = SOURCE_SECOND_TERM + offset;

  /*--- Assign turbulence model booleans ---*/

  bool spalartAllmaras = false, menterSst = false;

  switch (config->GetKindTurbModel()) {
    case TurbModel::NONE:
      SU2_MPI::Error("No turbulence model selected.", CURRENT_FUNCTION);
      break;
    case TurbModel::SA:
      spalartAllmaras = true;
      break;
    case TurbModel::SST:
      menterSst = true;
      break;
  }

  /*--- If the Menter SST model is used, store the constants of the model and determine the
        free stream values of the turbulent kinetic energy and dissipation rate. ---*/

  const su2double* constants = nullptr;
  su2double kineInf = 0.0, omegaInf = 0.0;

  if (menterSst) {
    constants = turbSolver->GetConstants();
    kineInf = turbSolver->GetTkeInf();
    omegaInf = turbSolver->GetOmegaInf();
  }

  /*--- Both SA and SST drive their interior loop through their own CScalarFlux_* edge kernel
   * (see CTurbSASolver, CTurbSSTSolver), so conv_term is never set here; this switch only checks
   * the config value. ---*/

  switch (config->GetKindConvNumSchemeTurb()) {
    case NO_CONVECTIVE:
      SU2_MPI::Error("Config file is missing the CONV_NUM_METHOD_TURB option.", CURRENT_FUNCTION);
      break;
    case SPACE_UPWIND:
      break;
    default:
      SU2_MPI::Error("Invalid convective scheme for the turbulence equations.", CURRENT_FUNCTION);
      break;
  }

  /*--- Definition of the source term integration scheme for each equation and mesh level ---*/

  for (auto iMGlevel = 0u; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
    auto& turbSourceFirstTerm = numerics[iMGlevel][TURB_SOL][sourceFirstTerm];

    if (spalartAllmaras)
      turbSourceFirstTerm = SAFactory<Indices>(nDim, config);
    else if (menterSst)
      turbSourceFirstTerm = new CSourcePieceWiseTurbSST<Indices>(nDim, nVarTurb, constants, kineInf, omegaInf, config);

    numerics[iMGlevel][TURB_SOL][sourceSecondTerm] = new CSourceNothing(nDim, nVarTurb, config);
  }

  /*--- Both SA and SST drive their boundaries through their own CScalarFlux_* edge kernel, so
   * neither needs conv_bound_term/visc_bound_term here. ---*/
}
/*--- Explicit instantiation of the template above, needed because it is defined in a cpp file, instead of hpp.
 * NEMO has no explicit instantiation: NEMO with a turbulence model is rejected at configuration. ---*/
template void CDriver::InstantiateTurbulentNumerics<CEulerVariable::CIndices<unsigned short>>(unsigned short, int,
                                                                                              const CConfig*,
                                                                                              const CSolver*,
                                                                                              CNumerics****&) const;

template void CDriver::InstantiateTurbulentNumerics<CIncEulerVariable::CIndices<unsigned short>>(unsigned short, int,
                                                                                                 const CConfig*,
                                                                                                 const CSolver*,
                                                                                                 CNumerics****&) const;

template <class Indices>
void CDriver::InstantiateTransitionNumerics(unsigned short nVarTrans, int offset, const CConfig* config,
                                            const CSolver* transSolver, CNumerics****& numerics) const {
  const int sourceFirstTerm = SOURCE_FIRST_TERM + offset;
  const int sourceSecondTerm = SOURCE_SECOND_TERM + offset;

  const bool lm = config->GetKindTransModel() == TurbTransModel::LM;

  /*--- lm drives its interior loop and boundaries through its own CScalarFlux_TransLM edge kernel
   * (see CTransLMSolver), so conv_term/visc_term/conv_bound_term/visc_bound_term are never set
   * here; this switch only checks the config value. ---*/

  switch (config->GetKindConvNumSchemeTurb()) {
    case NONE:
      SU2_MPI::Error("Config file is missing the CONV_NUM_METHOD_TURB option.", CURRENT_FUNCTION);
      break;
    case SPACE_UPWIND:
      break;
    default:
      SU2_MPI::Error("Invalid convective scheme for the transition equations.", CURRENT_FUNCTION);
      break;
  }

  /*--- Definition of the source term integration scheme for each equation and mesh level ---*/

  for (auto iMGlevel = 0u; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
    auto& transSourceFirstTerm = numerics[iMGlevel][TRANS_SOL][sourceFirstTerm];

    if (lm) transSourceFirstTerm = new CSourcePieceWiseTransLM<Indices>(nDim, nVarTrans, config);

    numerics[iMGlevel][TRANS_SOL][sourceSecondTerm] = new CSourceNothing(nDim, nVarTrans, config);
  }
}
/*--- Explicit instantiation of the template above, needed because it is defined in a cpp file, instead of hpp.
 * NEMO has no explicit instantiation: transition requires a turbulence model, which is rejected
 * for NEMO at configuration. ---*/
template void CDriver::InstantiateTransitionNumerics<CEulerVariable::CIndices<unsigned short>>(unsigned short, int,
                                                                                               const CConfig*,
                                                                                               const CSolver*,
                                                                                               CNumerics****&) const;

template void CDriver::InstantiateTransitionNumerics<CIncEulerVariable::CIndices<unsigned short>>(unsigned short, int,
                                                                                                  const CConfig*,
                                                                                                  const CSolver*,
                                                                                                  CNumerics****&) const;

template <class Indices>
void CDriver::InstantiateSpeciesNumerics(unsigned short nVarSpecies, int offset, const CConfig* config,
                                         const CSolver* speciesSolver, CNumerics****& numerics) const {
  const int sourceFirstTerm = SOURCE_FIRST_TERM + offset;
  const int sourceSecondTerm = SOURCE_SECOND_TERM + offset;

  /*--- Species transport drives its interior loop and boundaries through its own
   * CScalarFlux_Species edge kernel (see CSpeciesSolver), so conv_term/visc_term/
   * conv_bound_term/visc_bound_term are never set here; this switch only checks the config
   * value. ---*/

  switch (config->GetKindConvNumSchemeSpecies()) {
    case NONE:
      break;
    case SPACE_UPWIND:
      break;
    default:
      SU2_MPI::Error("Invalid convective scheme for the species transport equations. Use SCALAR_UPWIND.",
                     CURRENT_FUNCTION);
      break;
  }

  /*--- Definition of the source term integration scheme for each equation and mesh level ---*/

  for (auto iMGlevel = 0u; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
    if (config->GetAxisymmetric() == YES) {
      numerics[iMGlevel][SPECIES_SOL][sourceFirstTerm] =
          new CSourceAxisymmetricSpecies<Indices>(nDim, nVarSpecies, config);
    } else {
      numerics[iMGlevel][SPECIES_SOL][sourceFirstTerm] = new CSourceNothing(nDim, nVarSpecies, config);
    }
    if (config->GetCanteraCombustion()) {
      numerics[iMGlevel][SPECIES_SOL][sourceSecondTerm] = new CSourceCombustionSpecies(nDim, nVarSpecies, config);
    } else {
      numerics[iMGlevel][SPECIES_SOL][sourceSecondTerm] = new CSourceNothing(nDim, nVarSpecies, config);
    }
  }
}

/*--- Explicit instantiation of the template above, needed because it is defined in a cpp file, instead of hpp.
 * NEMO has no explicit instantiation: the call site below errors before reaching NEMO indices. ---*/
template void CDriver::InstantiateSpeciesNumerics<CEulerVariable::CIndices<unsigned short>>(unsigned short, int,
                                                                                            const CConfig*,
                                                                                            const CSolver*,
                                                                                            CNumerics****&) const;

template void CDriver::InstantiateSpeciesNumerics<CIncEulerVariable::CIndices<unsigned short>>(unsigned short, int,
                                                                                               const CConfig*,
                                                                                               const CSolver*,
                                                                                               CNumerics****&) const;

void CDriver::InitializeNumerics(CConfig* config, CGeometry** geometry, CSolver*** solver,
                                 CNumerics****& numerics) const {
  SU2_ZONE_SCOPED

  if (rank == MASTER_NODE)
    cout << endl
         << "------------------- Numerics Preprocessing ( Zone " << config->GetiZone() << " ) -------------------"
         << endl;

  unsigned short iMGlevel, iSol, nVarTemplate = 0, nVarFlow = 0, nVarNEMO = 0, nPrimVarNEMO = 0, nPrimVarGradNEMO = 0,
                                 nVarTrans = 0, nVarTurb = 0, nVarSpecies = 0, nVarAdjFlow = 0, nVarAdjTurb = 0,
                                 nVarFEM = 0, nVarRad = 0;

  numerics = new CNumerics***[config->GetnMGLevels() + 1]();

  bool compressible = false;
  bool incompressible = false;
  bool idealGas = (config->GetKindFluidModel() == STANDARD_AIR) || (config->GetKindFluidModel() == IDEAL_GAS);
  bool pressureBased = (config->GetKindIncompSystem() == IncompSystem::PRESSURE_BASED);
  bool roeLowDissipation = (config->GetKindRoeLowDiss() != NO_ROELOWDISS);

  /*--- Initialize some useful booleans ---*/
  bool euler, ns, nemoEuler, nemoNs, turbulent, adjEuler, adjNs, adjTurb, femEuler, femNs;
  bool fem, heat, transition, templateSolver;

  euler = ns = nemoEuler = nemoNs = turbulent = adjEuler = adjNs = adjTurb = femEuler = femNs = false;
  fem = heat = transition = templateSolver = false;
  bool species = false;

  /*--- Assign booleans ---*/
  switch (config->GetKindSolver()) {
    case MainSolver::TEMPLATE_SOLVER:
      templateSolver = true;
      break;

    case MainSolver::EULER:
    case MainSolver::DISC_ADJ_EULER:
      euler = compressible = true;
      break;

    case MainSolver::NAVIER_STOKES:
    case MainSolver::DISC_ADJ_NAVIER_STOKES:
      ns = compressible = true;
      species = (config->GetKindSpeciesModel() != SpeciesModel::NONE);
      break;

    case MainSolver::NEMO_EULER:
      nemoEuler = compressible = true;
      break;

    case MainSolver::NEMO_NAVIER_STOKES:
      nemoNs = compressible = true;
      break;

    case MainSolver::RANS:
    case MainSolver::DISC_ADJ_RANS:
      ns = compressible = turbulent = true;
      transition = (config->GetKindTransModel() == TurbTransModel::LM);
      species = config->GetKindSpeciesModel() != SpeciesModel::NONE;
      break;

    case MainSolver::INC_EULER:
    case MainSolver::DISC_ADJ_INC_EULER:
      euler = incompressible = true;
      break;

    case MainSolver::INC_NAVIER_STOKES:
    case MainSolver::DISC_ADJ_INC_NAVIER_STOKES:
      ns = incompressible = true;
      heat = config->GetWeaklyCoupledHeat();
      species = (config->GetKindSpeciesModel() != SpeciesModel::NONE);
      break;

    case MainSolver::INC_RANS:
    case MainSolver::DISC_ADJ_INC_RANS:
      ns = incompressible = turbulent = true;
      heat = config->GetWeaklyCoupledHeat();
      transition = (config->GetKindTransModel() == TurbTransModel::LM);
      species = (config->GetKindSpeciesModel() != SpeciesModel::NONE);
      break;

    case MainSolver::FEM_EULER:
    case MainSolver::DISC_ADJ_FEM_EULER:
      femEuler = compressible = true;
      break;

    case MainSolver::FEM_NAVIER_STOKES:
    case MainSolver::DISC_ADJ_FEM_NS:
      femNs = compressible = true;
      break;

    case MainSolver::FEM_RANS:
    case MainSolver::DISC_ADJ_FEM_RANS:
      femNs = compressible = true;
      break;

    case MainSolver::FEM_LES:
      femNs = compressible = true;
      break;

    case MainSolver::HEAT_EQUATION:
    case MainSolver::DISC_ADJ_HEAT:
      heat = true;
      break;

    case MainSolver::FEM_ELASTICITY:
    case MainSolver::DISC_ADJ_FEM:
      fem = true;
      heat = config->GetWeaklyCoupledHeat();
      break;

    case MainSolver::ADJ_EULER:
      adjEuler = euler = compressible = true;
      break;

    case MainSolver::ADJ_NAVIER_STOKES:
      adjNs = ns = compressible = true;
      turbulent = (config->GetKindTurbModel() != TurbModel::NONE);
      break;

    case MainSolver::ADJ_RANS:
      adjNs = ns = compressible = turbulent = true;
      adjTurb = !config->GetFrozenViscCont();
      break;

    default:
      break;
  }

  /*--- Number of variables for the template ---*/

  if (templateSolver) nVarFlow = solver[MESH_0][FLOW_SOL]->GetnVar();

  /*--- Number of variables for direct problem ---*/

  if (euler) nVarFlow = solver[MESH_0][FLOW_SOL]->GetnVar();
  if (ns) nVarFlow = solver[MESH_0][FLOW_SOL]->GetnVar();
  if (nemoEuler) nVarNEMO = solver[MESH_0][FLOW_SOL]->GetnVar();
  if (nemoNs) nVarNEMO = solver[MESH_0][FLOW_SOL]->GetnVar();
  if (turbulent) nVarTurb = solver[MESH_0][TURB_SOL]->GetnVar();
  if (transition) nVarTrans = solver[MESH_0][TRANS_SOL]->GetnVar();
  if (species) nVarSpecies = solver[MESH_0][SPECIES_SOL]->GetnVar();

  if (femEuler) nVarFlow = solver[MESH_0][FLOW_SOL]->GetnVar();
  if (femNs) nVarFlow = solver[MESH_0][FLOW_SOL]->GetnVar();

  if (fem) nVarFEM = solver[MESH_0][FEA_SOL]->GetnVar();

  if (config->AddRadiation()) nVarRad = solver[MESH_0][RAD_SOL]->GetnVar();

  /*--- Number of variables for adjoint problem ---*/

  if (adjEuler) nVarAdjFlow = solver[MESH_0][ADJFLOW_SOL]->GetnVar();
  if (adjNs) nVarAdjFlow = solver[MESH_0][ADJFLOW_SOL]->GetnVar();
  if (adjTurb) nVarAdjTurb = solver[MESH_0][ADJTURB_SOL]->GetnVar();

  /*--- Additional Variables required for NEMO solver ---*/

  if (nemoEuler || nemoNs) nPrimVarNEMO = solver[MESH_0][FLOW_SOL]->GetnPrimVar();
  if (nemoEuler || nemoNs) nPrimVarGradNEMO = solver[MESH_0][FLOW_SOL]->GetnPrimVarGrad();

  /*--- Definition of the Class for the numerical method:
    numerics_container[INSTANCE_LEVEL][MESH_LEVEL][EQUATION][EQ_TERM] ---*/

  for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
    numerics[iMGlevel] = new CNumerics**[MAX_SOLS];
    for (iSol = 0; iSol < MAX_SOLS; iSol++)
      numerics[iMGlevel][iSol] = new CNumerics*[MAX_TERMS * omp_get_max_threads()]();
  }

  /*--- Instantiate one numerics object per thread for each required term. ---*/

  for (int thread = 0; thread < omp_get_max_threads(); ++thread) {
    const int offset = thread * MAX_TERMS;

    const int convTerm = CONV_TERM + offset;
    const int viscTerm = VISC_TERM + offset;

    const int sourceFirstTerm = SOURCE_FIRST_TERM + offset;
    const int sourceSecondTerm = SOURCE_SECOND_TERM + offset;

    const int convBoundTerm = CONV_BOUND_TERM + offset;
    const int viscBoundTerm = VISC_BOUND_TERM + offset;

    const int feaTerm = FEA_TERM + offset;

    /*--- Solver definition for the template problem ---*/
    if (templateSolver) {
      /*--- Definition of the convective scheme for each equation and mesh level ---*/
      switch (config->GetKindConvNumSchemeTemplate()) {
        case SPACE_CENTERED:
        case SPACE_UPWIND:
          for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
            numerics[iMGlevel][TEMPLATE_SOL][convTerm] = new CConvectiveTemplate(nDim, nVarTemplate, config);
          break;
        default:
          SU2_MPI::Error("Convective scheme not implemented (template_solver).", CURRENT_FUNCTION);
          break;
      }

      /*--- Definition of the viscous scheme for each equation and mesh level ---*/
      for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
        numerics[iMGlevel][TEMPLATE_SOL][viscTerm] = new CViscousTemplate(nDim, nVarTemplate, config);

      /*--- Definition of the source term integration scheme for each equation and mesh level ---*/
      for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
        numerics[iMGlevel][TEMPLATE_SOL][sourceFirstTerm] = new CSourceTemplate(nDim, nVarTemplate, config);

      /*--- Definition of the boundary condition method ---*/
      for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
        numerics[iMGlevel][TEMPLATE_SOL][convBoundTerm] = new CConvectiveTemplate(nDim, nVarTemplate, config);
      }
    }

    /*--- Solver definition for the Potential, Euler, Navier-Stokes problems ---*/
    if ((euler) || (ns)) {
      /*--- Definition of the convective scheme for each equation and mesh level ---*/
      switch (config->GetKindConvNumSchemeFlow()) {
        case NO_CONVECTIVE:
          SU2_MPI::Error("Config file is missing the CONV_NUM_METHOD_FLOW option.", CURRENT_FUNCTION);
          break;

        case SPACE_CENTERED:
          if (compressible) {
            /*--- "conv_term" is not instantiated as all compressible centered schemes are vectorized. ---*/

            /*--- Definition of the boundary condition method ---*/
            for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
              numerics[iMGlevel][FLOW_SOL][convBoundTerm] = new CUpwRoeFlow(nDim, nVarFlow, config, false);
          }
          if (incompressible) {
            if (!pressureBased) {
              /*--- Incompressible flow, use preconditioning method ---*/
              switch (config->GetKindCenteredFlow()) {
                case CENTERED::LAX:
                  numerics[MESH_0][FLOW_SOL][convTerm] = new CCentLaxIncFlow(nDim, nVarFlow, config);
                  break;
                case CENTERED::LD2:
                case CENTERED::JST:
                  numerics[MESH_0][FLOW_SOL][convTerm] = new CCentJSTIncFlow(nDim, nVarFlow, config);
                  break;
                default:
                  SU2_MPI::Error(
                      "Invalid centered scheme or not implemented.\n Currently, only JST and LAX-FRIEDRICH are "
                      "available for density based incompressible flows.",
                      CURRENT_FUNCTION);
                  break;
              }
              for (iMGlevel = 1; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
                numerics[iMGlevel][FLOW_SOL][convTerm] = new CCentLaxIncFlow(nDim, nVarFlow, config);
              /*--- Definition of the boundary condition method ---*/
              for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
                numerics[iMGlevel][FLOW_SOL][convBoundTerm] = new CUpwFDSIncFlow(nDim, nVarFlow, config);

            } else {
              /*--- Incompressible flow, use pressure-based method ---*/
              switch (config->GetKindCenteredFlow()) {
                case CENTERED::CDS:
                  numerics[MESH_0][FLOW_SOL][convTerm] = new CPBConvectionCentral(nDim, nVarFlow, config);
                  break;
                default:
                  SU2_MPI::Error(
                      "Invalid centered scheme or not implemented.\n Currently, only CDS is available for pressure "
                      "based incompressible flows.",
                      CURRENT_FUNCTION);
              }
              for (iMGlevel = 1; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
                numerics[iMGlevel][FLOW_SOL][convTerm] = new CPBConvectionCentral(nDim, nVarFlow, config);
              /*--- Definition of the boundary condition method ---*/
              for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
                numerics[iMGlevel][FLOW_SOL][convBoundTerm] = new CPBConvectionUpwind(nDim, nVarFlow, config);
            }
          }
          break;
        case SPACE_UPWIND:
          if (compressible) {
            /*--- Compressible flow ---*/
            switch (config->GetKindUpwindFlow()) {
              case UPWIND::ROE:
                if (idealGas) {
                  for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
                    numerics[iMGlevel][FLOW_SOL][convTerm] = new CUpwRoeFlow(nDim, nVarFlow, config, roeLowDissipation);
                    numerics[iMGlevel][FLOW_SOL][convBoundTerm] = new CUpwRoeFlow(nDim, nVarFlow, config, false);
                  }
                } else {
                  for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
                    numerics[iMGlevel][FLOW_SOL][convTerm] = new CUpwGeneralRoeFlow(nDim, nVarFlow, config);
                    numerics[iMGlevel][FLOW_SOL][convBoundTerm] = new CUpwGeneralRoeFlow(nDim, nVarFlow, config);
                  }
                }
                break;

              case UPWIND::AUSM:
                for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
                  numerics[iMGlevel][FLOW_SOL][convTerm] = new CUpwAUSMFlow(nDim, nVarFlow, config);
                  numerics[iMGlevel][FLOW_SOL][convBoundTerm] = new CUpwAUSMFlow(nDim, nVarFlow, config);
                }
                break;

              case UPWIND::AUSMPLUSUP:
                for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
                  numerics[iMGlevel][FLOW_SOL][convTerm] = new CUpwAUSMPLUSUPFlow(nDim, nVarFlow, config);
                  numerics[iMGlevel][FLOW_SOL][convBoundTerm] = new CUpwAUSMPLUSUPFlow(nDim, nVarFlow, config);
                }
                break;

              case UPWIND::AUSMPLUSUP2:
                for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
                  numerics[iMGlevel][FLOW_SOL][convTerm] = new CUpwAUSMPLUSUP2Flow(nDim, nVarFlow, config);
                  numerics[iMGlevel][FLOW_SOL][convBoundTerm] = new CUpwAUSMPLUSUP2Flow(nDim, nVarFlow, config);
                }
                break;

              case UPWIND::TURKEL:
                for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
                  numerics[iMGlevel][FLOW_SOL][convTerm] = new CUpwTurkelFlow(nDim, nVarFlow, config);
                  numerics[iMGlevel][FLOW_SOL][convBoundTerm] = new CUpwTurkelFlow(nDim, nVarFlow, config);
                }
                break;

              case UPWIND::L2ROE:
                for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
                  numerics[iMGlevel][FLOW_SOL][convTerm] = new CUpwL2RoeFlow(nDim, nVarFlow, config);
                  numerics[iMGlevel][FLOW_SOL][convBoundTerm] = new CUpwL2RoeFlow(nDim, nVarFlow, config);
                }
                break;
              case UPWIND::LMROE:
                for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
                  numerics[iMGlevel][FLOW_SOL][convTerm] = new CUpwLMRoeFlow(nDim, nVarFlow, config);
                  numerics[iMGlevel][FLOW_SOL][convBoundTerm] = new CUpwLMRoeFlow(nDim, nVarFlow, config);
                }
                break;

              case UPWIND::SLAU:
                for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
                  numerics[iMGlevel][FLOW_SOL][convTerm] = new CUpwSLAUFlow(nDim, nVarFlow, config, roeLowDissipation);
                  numerics[iMGlevel][FLOW_SOL][convBoundTerm] = new CUpwSLAUFlow(nDim, nVarFlow, config, false);
                }
                break;

              case UPWIND::SLAU2:
                for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
                  numerics[iMGlevel][FLOW_SOL][convTerm] = new CUpwSLAU2Flow(nDim, nVarFlow, config, roeLowDissipation);
                  numerics[iMGlevel][FLOW_SOL][convBoundTerm] = new CUpwSLAU2Flow(nDim, nVarFlow, config, false);
                }
                break;

              case UPWIND::HLLC:
                if (idealGas) {
                  for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
                    numerics[iMGlevel][FLOW_SOL][convTerm] = new CUpwHLLCFlow(nDim, nVarFlow, config);
                    numerics[iMGlevel][FLOW_SOL][convBoundTerm] = new CUpwHLLCFlow(nDim, nVarFlow, config);
                  }
                } else {
                  for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
                    numerics[iMGlevel][FLOW_SOL][convTerm] = new CUpwGeneralHLLCFlow(nDim, nVarFlow, config);
                    numerics[iMGlevel][FLOW_SOL][convBoundTerm] = new CUpwGeneralHLLCFlow(nDim, nVarFlow, config);
                  }
                }
                break;

              case UPWIND::MSW:
                for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
                  numerics[iMGlevel][FLOW_SOL][convTerm] = new CUpwMSWFlow(nDim, nVarFlow, config);
                  numerics[iMGlevel][FLOW_SOL][convBoundTerm] = new CUpwMSWFlow(nDim, nVarFlow, config);
                }
                break;

              default:
                SU2_MPI::Error("Invalid upwind scheme or not implemented.", CURRENT_FUNCTION);
                break;
            }
          }
          if (incompressible) {
            if (!pressureBased) {
              /*--- Incompressible flow, use artificial compressibility method ---*/
              switch (config->GetKindUpwindFlow()) {
                case UPWIND::FDS:
                  for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
                    numerics[iMGlevel][FLOW_SOL][convTerm] = new CUpwFDSIncFlow(nDim, nVarFlow, config);
                    numerics[iMGlevel][FLOW_SOL][convBoundTerm] = new CUpwFDSIncFlow(nDim, nVarFlow, config);
                  }
                  break;
                default:
                  SU2_MPI::Error(
                      "Invalid upwind scheme or not implemented.\n Currently, only FDS is available for density based "
                      "incompressible flows.",
                      CURRENT_FUNCTION);
                  break;
              }
            } else {
              /*--- Incompressible flow, use pressure based method ---*/
              switch (config->GetKindUpwindFlow()) {
                case UPWIND::UDS:
                  for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
                    numerics[iMGlevel][FLOW_SOL][convTerm] = new CPBConvectionUpwind(nDim, nVarFlow, config);
                    numerics[iMGlevel][FLOW_SOL][convBoundTerm] = new CPBConvectionUpwind(nDim, nVarFlow, config);
                  }
                  break;
                default:
                  SU2_MPI::Error(
                      "Invalid upwind scheme or not implemented.\n Currently, only UDS is available for pressure based "
                      "incompressible flows.",
                      CURRENT_FUNCTION);
                  break;
              }
            }
          }
          break;

        default:
          SU2_MPI::Error("Invalid convective scheme for the Euler / Navier-Stokes equations.", CURRENT_FUNCTION);
          break;
      }

      /*--- Definition of the viscous scheme for each equation and mesh level ---*/
      if (compressible) {
        if (idealGas) {
          /*--- Compressible flow Ideal gas ---*/
          numerics[MESH_0][FLOW_SOL][viscTerm] = new CAvgGradFlow(nDim, nVarFlow, true, config);
          for (iMGlevel = 1; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
            numerics[iMGlevel][FLOW_SOL][viscTerm] = new CAvgGradFlow(nDim, nVarFlow, false, config);

          /*--- Definition of the boundary condition method ---*/
          for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
            numerics[iMGlevel][FLOW_SOL][viscBoundTerm] = new CAvgGradFlow(nDim, nVarFlow, false, config);

        } else {
          /*--- Compressible flow Real gas ---*/
          numerics[MESH_0][FLOW_SOL][viscTerm] = new CGeneralAvgGradFlow(nDim, nVarFlow, true, config);
          for (iMGlevel = 1; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
            numerics[iMGlevel][FLOW_SOL][viscTerm] = new CGeneralAvgGradFlow(nDim, nVarFlow, false, config);

          /*--- Definition of the boundary condition method ---*/
          for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
            numerics[iMGlevel][FLOW_SOL][viscBoundTerm] = new CGeneralAvgGradFlow(nDim, nVarFlow, false, config);
        }
      }
      if (incompressible) {
        /*--- Incompressible flow, use preconditioning method ---*/
        numerics[MESH_0][FLOW_SOL][viscTerm] = new CAvgGradIncFlow(nDim, nVarFlow, true, config);
        for (iMGlevel = 1; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
          numerics[iMGlevel][FLOW_SOL][viscTerm] = new CAvgGradIncFlow(nDim, nVarFlow, false, config);

        /*--- Definition of the boundary condition method ---*/
        for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
          numerics[iMGlevel][FLOW_SOL][viscBoundTerm] = new CAvgGradIncFlow(nDim, nVarFlow, false, config);
      }

      /*--- Definition of the source term integration scheme for each equation and mesh level ---*/
      for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
        if (config->GetBodyForce() == YES) {
          if (incompressible)
            numerics[iMGlevel][FLOW_SOL][sourceFirstTerm] = new CSourceIncBodyForce(nDim, nVarFlow, config);
          else
            numerics[iMGlevel][FLOW_SOL][sourceFirstTerm] = new CSourceBodyForce(nDim, nVarFlow, config);
        } else if (incompressible && (config->GetKindStreamwisePeriodic() != EnumStreamwisePeriodic::NONE)) {
          numerics[iMGlevel][FLOW_SOL][sourceFirstTerm] = new CSourceIncStreamwisePeriodic(nDim, nVarFlow, config);
        } else if (incompressible && (config->GetKindDensityModel() == IncDensitymodel::BOUSSINESQ)) {
          numerics[iMGlevel][FLOW_SOL][sourceFirstTerm] = new CSourceBoussinesq(nDim, nVarFlow, config);
        } else if (config->GetRotatingFrame() == YES) {
          if (incompressible)
            numerics[iMGlevel][FLOW_SOL][sourceFirstTerm] = new CSourceIncRotatingFrameFlow(nDim, nVarFlow, config);
          else
            numerics[iMGlevel][FLOW_SOL][sourceFirstTerm] = new CSourceRotatingFrameFlow(nDim, nVarFlow, config);
        } else if (config->GetAxisymmetric() == YES) {
          if (incompressible)
            numerics[iMGlevel][FLOW_SOL][sourceFirstTerm] = new CSourceIncAxisymmetricFlow(nDim, nVarFlow, config);
          else if (idealGas)
            numerics[iMGlevel][FLOW_SOL][sourceFirstTerm] = new CSourceAxisymmetricFlow(nDim, nVarFlow, config);
          else
            numerics[iMGlevel][FLOW_SOL][sourceFirstTerm] = new CSourceGeneralAxisymmetricFlow(nDim, nVarFlow, config);
        } else if (config->GetGravityForce() == YES) {
          numerics[iMGlevel][FLOW_SOL][sourceFirstTerm] = new CSourceGravity(nDim, nVarFlow, config);
        } else {
          numerics[iMGlevel][FLOW_SOL][sourceFirstTerm] = new CSourceNothing(nDim, nVarFlow, config);
        }

        /*--- At the moment it is necessary to have the RHT equation in order to have a volumetric heat source. ---*/
        if (config->AddRadiation())
          numerics[iMGlevel][FLOW_SOL][sourceSecondTerm] = new CSourceRadiation(nDim, nVarFlow, config);
        else if ((incompressible && (config->GetKindStreamwisePeriodic() != EnumStreamwisePeriodic::NONE)) &&
                 (config->GetEnergyEquation() && !config->GetStreamwisePeriodicTemperature()))
          numerics[iMGlevel][FLOW_SOL][sourceSecondTerm] =
              new CSourceIncStreamwisePeriodicOutlet(nDim, nVarFlow, config);
        else if (config->GetVorticityConfinement() == YES) {
          /*--- Vorticity Confinement term as a second source term to allow the use of VC along with other source terms
           * ---*/
          numerics[iMGlevel][FLOW_SOL][sourceSecondTerm] = new CSourceVorticityConfinement(nDim, nVarFlow, config);
        } else
          numerics[iMGlevel][FLOW_SOL][sourceSecondTerm] = new CSourceNothing(nDim, nVarFlow, config);
      }
    }

    /*--- Solver definition for the Potential, Euler, Navier-Stokes NEMO problems ---*/

    if (nemoEuler || nemoNs) {
      /*--- Definition of the convective scheme for each equation and mesh level ---*/
      switch (config->GetKindConvNumSchemeFlow()) {
        case NO_CONVECTIVE:
          SU2_MPI::Error("Config file is missing the CONV_NUM_METHOD_FLOW option.", CURRENT_FUNCTION);
          break;

        case SPACE_CENTERED:
          if (compressible) {
            /*--- Compressible flow ---*/
            switch (config->GetKindCenteredFlow()) {
              case CENTERED::LAX:
                numerics[MESH_0][FLOW_SOL][convTerm] =
                    new CCentLaxNEMO(nDim, nVarNEMO, nPrimVarNEMO, nPrimVarGradNEMO, config);
                break;
              default:
                SU2_MPI::Error("Invalid centered scheme or not implemented.", CURRENT_FUNCTION);
                break;
            }

            for (iMGlevel = 1; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
              numerics[iMGlevel][FLOW_SOL][convTerm] =
                  new CCentLaxNEMO(nDim, nVarNEMO, nPrimVarNEMO, nPrimVarGradNEMO, config);

            /*--- Definition of the boundary condition method ---*/
            for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
              numerics[iMGlevel][FLOW_SOL][convBoundTerm] =
                  new CUpwRoeNEMO(nDim, nVarNEMO, nPrimVarNEMO, nPrimVarGradNEMO, config);
          }
          break;
        case SPACE_UPWIND:
          if (compressible) {
            /*--- Compressible flow ---*/
            switch (config->GetKindUpwindFlow()) {
              case UPWIND::ROE:
                for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
                  numerics[iMGlevel][FLOW_SOL][convTerm] =
                      new CUpwRoeNEMO(nDim, nVarNEMO, nPrimVarNEMO, nPrimVarGradNEMO, config);
                  numerics[iMGlevel][FLOW_SOL][convBoundTerm] =
                      new CUpwRoeNEMO(nDim, nVarNEMO, nPrimVarNEMO, nPrimVarGradNEMO, config);
                }
                break;

              case UPWIND::AUSM:
                for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
                  numerics[iMGlevel][FLOW_SOL][convTerm] =
                      new CUpwAUSMNEMO(nDim, nVarNEMO, nPrimVarNEMO, nPrimVarGradNEMO, config);
                  numerics[iMGlevel][FLOW_SOL][convBoundTerm] =
                      new CUpwAUSMNEMO(nDim, nVarNEMO, nPrimVarNEMO, nPrimVarGradNEMO, config);
                }
                break;

              case UPWIND::AUSMPLUSUP2:
                for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
                  numerics[iMGlevel][FLOW_SOL][convTerm] =
                      new CUpwAUSMPLUSUP2NEMO(nDim, nVarNEMO, nPrimVarNEMO, nPrimVarGradNEMO, config);
                  numerics[iMGlevel][FLOW_SOL][convBoundTerm] =
                      new CUpwAUSMPLUSUP2NEMO(nDim, nVarNEMO, nPrimVarNEMO, nPrimVarGradNEMO, config);
                }
                break;

              case UPWIND::AUSMPLUSM:
                for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
                  numerics[iMGlevel][FLOW_SOL][convTerm] =
                      new CUpwAUSMPLUSMNEMO(nDim, nVarNEMO, nPrimVarNEMO, nPrimVarGradNEMO, config);
                  numerics[iMGlevel][FLOW_SOL][convBoundTerm] =
                      new CUpwAUSMPLUSMNEMO(nDim, nVarNEMO, nPrimVarNEMO, nPrimVarGradNEMO, config);
                }
                break;

              case UPWIND::MSW:
                for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
                  numerics[iMGlevel][FLOW_SOL][convTerm] =
                      new CUpwMSWNEMO(nDim, nVarNEMO, nPrimVarNEMO, nPrimVarGradNEMO, config);
                  numerics[iMGlevel][FLOW_SOL][convBoundTerm] =
                      new CUpwMSWNEMO(nDim, nVarNEMO, nPrimVarNEMO, nPrimVarGradNEMO, config);
                }
                break;

              default:
                SU2_MPI::Error("Invalid upwind scheme or not implemented.", CURRENT_FUNCTION);
                break;
            }
          }
          break;

        default:
          SU2_MPI::Error("Invalid convective scheme for the NEMO Euler / Navier-Stokes equations.", CURRENT_FUNCTION);
          break;
      }

      /*--- Definition of the viscous scheme for each equation and mesh level ---*/
      if (compressible) {
        numerics[MESH_0][FLOW_SOL][viscTerm] =
            new CAvgGradCorrectedNEMO(nDim, nVarNEMO, nPrimVarNEMO, nPrimVarGradNEMO, config);
        for (iMGlevel = 1; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
          numerics[iMGlevel][FLOW_SOL][viscTerm] =
              new CAvgGradNEMO(nDim, nVarNEMO, nPrimVarNEMO, nPrimVarGradNEMO, config);

        /*--- Definition of the boundary condition method ---*/
        for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
          numerics[iMGlevel][FLOW_SOL][viscBoundTerm] =
              new CAvgGradNEMO(nDim, nVarNEMO, nPrimVarNEMO, nPrimVarGradNEMO, config);
      }

      /*--- Definition of the source term integration scheme for each equation and mesh level ---*/
      for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
        numerics[iMGlevel][FLOW_SOL][sourceFirstTerm] =
            new CSourceNEMO(nDim, nVarNEMO, nPrimVarNEMO, nPrimVarGradNEMO, config);
        numerics[iMGlevel][FLOW_SOL][sourceSecondTerm] = new CSourceNothing(nDim, nVarNEMO, config);
      }
    }

    /*--- Riemann solver definition for the Euler, Navier-Stokes problems for the FEM discretization. ---*/
    if ((femEuler) || (femNs)) {
      switch (config->GetRiemannSolverFEM()) {
        case UPWIND::ROE:
        case UPWIND::LAX_FRIEDRICH:
          /* Hard coded optimized implementation is used in the DG solver. No need to allocate the
             corresponding entry in numerics. */
          break;

        case UPWIND::AUSM:
          for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
            numerics[iMGlevel][FLOW_SOL][convTerm] = new CUpwAUSMFlow(nDim, nVarFlow, config);
            numerics[iMGlevel][FLOW_SOL][convBoundTerm] = new CUpwAUSMFlow(nDim, nVarFlow, config);
          }
          break;

        case UPWIND::TURKEL:
          for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
            numerics[iMGlevel][FLOW_SOL][convTerm] = new CUpwTurkelFlow(nDim, nVarFlow, config);
            numerics[iMGlevel][FLOW_SOL][convBoundTerm] = new CUpwTurkelFlow(nDim, nVarFlow, config);
          }
          break;

        case UPWIND::HLLC:
          for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
            numerics[iMGlevel][FLOW_SOL][convTerm] = new CUpwHLLCFlow(nDim, nVarFlow, config);
            numerics[iMGlevel][FLOW_SOL][convBoundTerm] = new CUpwHLLCFlow(nDim, nVarFlow, config);
          }
          break;

        case UPWIND::MSW:
          for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
            numerics[iMGlevel][FLOW_SOL][convTerm] = new CUpwMSWFlow(nDim, nVarFlow, config);
            numerics[iMGlevel][FLOW_SOL][convBoundTerm] = new CUpwMSWFlow(nDim, nVarFlow, config);
          }
          break;

        default:
          SU2_MPI::Error("Riemann solver not implemented.", CURRENT_FUNCTION);
          break;
      }
    }

    /*--- Solver definition for the turbulent model problem ---*/

    if (turbulent) {
      if (incompressible)
        InstantiateTurbulentNumerics<CIncEulerVariable::CIndices<unsigned short>>(nVarTurb, offset, config,
                                                                                  solver[MESH_0][TURB_SOL], numerics);
      else
        InstantiateTurbulentNumerics<CEulerVariable::CIndices<unsigned short>>(nVarTurb, offset, config,
                                                                               solver[MESH_0][TURB_SOL], numerics);
    }

    /*--- Solver definition for the transition model problem ---*/
    if (transition) {
      if (incompressible)
        InstantiateTransitionNumerics<CIncEulerVariable::CIndices<unsigned short>>(nVarTrans, offset, config,
                                                                                   solver[MESH_0][TRANS_SOL], numerics);
      else
        InstantiateTransitionNumerics<CEulerVariable::CIndices<unsigned short>>(nVarTrans, offset, config,
                                                                                solver[MESH_0][TRANS_SOL], numerics);
    }

    /*--- Solver definition for the species transport problem ---*/

    if (species) {
      if (incompressible)
        InstantiateSpeciesNumerics<CIncEulerVariable::CIndices<unsigned short>>(nVarSpecies, offset, config,
                                                                                solver[MESH_0][SPECIES_SOL], numerics);
      else if (compressible)
        InstantiateSpeciesNumerics<CEulerVariable::CIndices<unsigned short>>(nVarSpecies, offset, config,
                                                                             solver[MESH_0][SPECIES_SOL], numerics);
      else
        SU2_MPI::Error("Species transport only available for standard compressible and incompressible flow.",
                       CURRENT_FUNCTION);
    }

    /*--- Solver definition of the finite volume heat solver  ---*/
    if (heat) {
      /*--- Heat drives its interior loop and boundaries through its own CScalarFlux_Heat edge
       * kernel (see CHeatSolver), so convTerm/viscTerm/convBoundTerm/viscBoundTerm are never
       * set here; this switch only checks the config value. ---*/

      switch (config->GetKindConvNumSchemeHeat()) {
        case SPACE_UPWIND:
          break;
        default:
          SU2_MPI::Error("Invalid convective scheme for the heat transfer equations.", CURRENT_FUNCTION);
          break;
      }
    }

    /*--- The pressure correction (Poisson) equation drives its own CScalarFlux_Poisson edge
     * kernel (see CPoissonSolver) and imposes its boundaries strongly, so no numerics are set
     * here for POISSON_SOL. ---*/

    /*--- Solver definition for the radiation model problem ---*/

    if (config->AddRadiation()) {
      /*--- Definition of the viscous scheme for each equation and mesh level ---*/
      numerics[MESH_0][RAD_SOL][VISC_TERM] = new CAvgGradCorrectedP1(nDim, nVarRad, config);

      /*--- Definition of the source term integration scheme for each equation and mesh level ---*/
      numerics[MESH_0][RAD_SOL][SOURCE_FIRST_TERM] = new CSourceP1(nDim, nVarRad, config);

      /*--- Definition of the boundary condition method ---*/
      numerics[MESH_0][RAD_SOL][VISC_BOUND_TERM] = new CAvgGradCorrectedP1(nDim, nVarRad, config);
    }

    /*--- Solver definition for the flow adjoint problem ---*/

    if (adjEuler || adjNs) {
      if (incompressible)
        SU2_MPI::Error("Convective schemes not implemented for incompressible continuous adjoint.", CURRENT_FUNCTION);

      /*--- Definition of the convective scheme for each equation and mesh level ---*/

      switch (config->GetKindConvNumSchemeAdjFlow()) {
        case NO_CONVECTIVE:
          SU2_MPI::Error("Config file is missing the CONV_NUM_METHOD_ADJFLOW option.", CURRENT_FUNCTION);
          break;

        case SPACE_CENTERED:

          if (compressible) {
            /*--- Compressible flow ---*/

            switch (config->GetKindCenteredAdjFlow()) {
              case CENTERED::LAX:
                numerics[MESH_0][ADJFLOW_SOL][convTerm] = new CCentLaxAdjFlow(nDim, nVarAdjFlow, config);
                break;
              case CENTERED::JST:
                numerics[MESH_0][ADJFLOW_SOL][convTerm] = new CCentJSTAdjFlow(nDim, nVarAdjFlow, config);
                break;
              default:
                SU2_MPI::Error("Centered scheme not implemented.", CURRENT_FUNCTION);
                break;
            }

            for (iMGlevel = 1; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
              numerics[iMGlevel][ADJFLOW_SOL][convTerm] = new CCentLaxAdjFlow(nDim, nVarAdjFlow, config);

            for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
              numerics[iMGlevel][ADJFLOW_SOL][convBoundTerm] = new CUpwRoeAdjFlow(nDim, nVarAdjFlow, config);
          }
          break;

        case SPACE_UPWIND:

          if (compressible) {
            /*--- Compressible flow ---*/

            switch (config->GetKindUpwindAdjFlow()) {
              case UPWIND::ROE:
                for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
                  numerics[iMGlevel][ADJFLOW_SOL][convTerm] = new CUpwRoeAdjFlow(nDim, nVarAdjFlow, config);
                  numerics[iMGlevel][ADJFLOW_SOL][convBoundTerm] = new CUpwRoeAdjFlow(nDim, nVarAdjFlow, config);
                }
                break;
              default:
                SU2_MPI::Error("Upwind scheme not implemented.", CURRENT_FUNCTION);
                break;
            }
          }
          break;

        default:
          SU2_MPI::Error("Invalid convective scheme for the continuous adjoint Euler / Navier-Stokes equations.",
                         CURRENT_FUNCTION);
          break;
      }

      /*--- Definition of the viscous scheme for each equation and mesh level ---*/

      if (compressible) {
        /*--- Compressible flow ---*/

        numerics[MESH_0][ADJFLOW_SOL][viscTerm] = new CAvgGradCorrectedAdjFlow(nDim, nVarAdjFlow, config);
        numerics[MESH_0][ADJFLOW_SOL][viscBoundTerm] = new CAvgGradAdjFlow(nDim, nVarAdjFlow, config);

        for (iMGlevel = 1; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
          numerics[iMGlevel][ADJFLOW_SOL][viscTerm] = new CAvgGradAdjFlow(nDim, nVarAdjFlow, config);
          numerics[iMGlevel][ADJFLOW_SOL][viscBoundTerm] = new CAvgGradAdjFlow(nDim, nVarAdjFlow, config);
        }
      }

      /*--- Definition of the source term integration scheme for each equation and mesh level ---*/

      for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
        /*--- Note that RANS is incompatible with Axisymmetric or Rotational (Fix it!) ---*/

        if (compressible) {
          if (adjNs) {
            numerics[iMGlevel][ADJFLOW_SOL][sourceFirstTerm] = new CSourceViscousAdjFlow(nDim, nVarAdjFlow, config);

            if (config->GetRotatingFrame() == YES)
              numerics[iMGlevel][ADJFLOW_SOL][sourceSecondTerm] =
                  new CSourceRotatingFrameAdjFlow(nDim, nVarAdjFlow, config);
            else
              numerics[iMGlevel][ADJFLOW_SOL][sourceSecondTerm] =
                  new CSourceConservativeAdjFlow(nDim, nVarAdjFlow, config);

          }

          else {
            if (config->GetRotatingFrame() == YES)
              numerics[iMGlevel][ADJFLOW_SOL][sourceFirstTerm] =
                  new CSourceRotatingFrameAdjFlow(nDim, nVarAdjFlow, config);
            else if (config->GetAxisymmetric() == YES)
              numerics[iMGlevel][ADJFLOW_SOL][sourceFirstTerm] =
                  new CSourceAxisymmetricAdjFlow(nDim, nVarAdjFlow, config);
            else
              numerics[iMGlevel][ADJFLOW_SOL][sourceFirstTerm] = new CSourceNothing(nDim, nVarAdjFlow, config);

            numerics[iMGlevel][ADJFLOW_SOL][sourceSecondTerm] = new CSourceNothing(nDim, nVarAdjFlow, config);
          }
        }
      }
    }

    /*--- Solver definition for the turbulent adjoint problem ---*/
    if (adjTurb) {
      if (config->GetKindTurbModel() != TurbModel::SA)
        SU2_MPI::Error("Only the SA turbulence model can be used with the continuous adjoint solver.",
                       CURRENT_FUNCTION);

      /*--- Definition of the convective scheme for each equation and mesh level ---*/
      switch (config->GetKindConvNumSchemeAdjTurb()) {
        case NO_CONVECTIVE:
          SU2_MPI::Error("Config file is missing the CONV_NUM_METHOD_ADJTURB option.", CURRENT_FUNCTION);
          break;
        case SPACE_UPWIND:
          for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
            numerics[iMGlevel][ADJTURB_SOL][convTerm] = new CUpwScaAdjTurb(nDim, nVarAdjTurb, config);
          break;
        default:
          SU2_MPI::Error("Convective scheme not implemented (adjoint turbulence).", CURRENT_FUNCTION);
          break;
      }

      /*--- Definition of the viscous scheme for each equation and mesh level ---*/
      for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
        numerics[iMGlevel][ADJTURB_SOL][viscTerm] = new CAvgGradCorrectedAdjTurb(nDim, nVarAdjTurb, config);

      /*--- Definition of the source term integration scheme for each equation and mesh level ---*/
      for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
        numerics[iMGlevel][ADJTURB_SOL][sourceFirstTerm] = new CSourcePieceWiseAdjTurb(nDim, nVarAdjTurb, config);
        numerics[iMGlevel][ADJTURB_SOL][sourceSecondTerm] = new CSourceConservativeAdjTurb(nDim, nVarAdjTurb, config);
      }

      /*--- Definition of the boundary condition method ---*/
      for (iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++)
        numerics[iMGlevel][ADJTURB_SOL][convBoundTerm] = new CUpwLinAdjTurb(nDim, nVarAdjTurb, config);
    }

    /*--- Numerics definition for FEM-like problems. ---*/

    if (fem) {
      /*--- Initialize the container for FEA_TERM. This will be the only one for most of the cases. ---*/
      switch (config->GetGeometricConditions()) {
        case StructDeformation::SMALL:
          switch (config->GetMaterialModel()) {
            case StructModel::LINEAR_ELASTIC:
              numerics[MESH_0][FEA_SOL][feaTerm] = new CFEALinearElasticity(nDim, nVarFEM, config);
              break;
            default:
              SU2_MPI::Error("Material model does not correspond to geometric conditions.", CURRENT_FUNCTION);
              break;
          }
          break;
        case StructDeformation::LARGE:
          switch (config->GetMaterialModel()) {
            case StructModel::LINEAR_ELASTIC:
              SU2_MPI::Error("Material model does not correspond to geometric conditions.", CURRENT_FUNCTION);
              break;
            case StructModel::NEO_HOOKEAN:
              if (config->GetMaterialCompressibility() == StructCompress::COMPRESSIBLE) {
                numerics[MESH_0][FEA_SOL][feaTerm] = new CFEMNeoHookeanComp(nDim, nVarFEM, config);
              } else {
                SU2_MPI::Error("Material model not implemented.", CURRENT_FUNCTION);
              }
              break;
            case StructModel::KNOWLES:
              if (config->GetMaterialCompressibility() == StructCompress::NEARLY_INCOMP) {
                numerics[MESH_0][FEA_SOL][feaTerm] = new CFEMKnowlesNearInc(nDim, nVarFEM, config);
              } else {
                SU2_MPI::Error("Material model not implemented.", CURRENT_FUNCTION);
              }
              break;
            case StructModel::IDEAL_DE:
              if (config->GetMaterialCompressibility() == StructCompress::NEARLY_INCOMP) {
                numerics[MESH_0][FEA_SOL][feaTerm] = new CFEMIdealDE(nDim, nVarFEM, config);
              } else {
                SU2_MPI::Error("Material model not implemented.", CURRENT_FUNCTION);
              }
              break;
          }
          break;
      }

      /*--- The following definitions only make sense if we have a non-linear solution. ---*/
      if (config->GetGeometricConditions() == StructDeformation::LARGE) {
        /*--- This allocates a container for electromechanical effects. ---*/

        bool deEffects = config->GetDEEffects();
        if (deEffects) numerics[MESH_0][FEA_SOL][DE_TERM + offset] = new CFEMDielectricElastomer(nDim, nVarFEM, config);

        ifstream propertiesFile;

        string filename = config->GetFEAFileName();

        propertiesFile.open(filename.data(), ios::in);

        /*--- In case there is a properties file, containers are allocated for a number of material models. ---*/

        if (!(propertiesFile.fail())) {
          numerics[MESH_0][FEA_SOL][MAT_NHCOMP + offset] = new CFEMNeoHookeanComp(nDim, nVarFEM, config);
          numerics[MESH_0][FEA_SOL][MAT_IDEALDE + offset] = new CFEMIdealDE(nDim, nVarFEM, config);
          numerics[MESH_0][FEA_SOL][MAT_KNOWLES + offset] = new CFEMKnowlesNearInc(nDim, nVarFEM, config);
        }
      }
    }

    /*--- Instantiate the numerics for the mesh solver. ---*/
    if (config->GetDeformMesh())
      numerics[MESH_0][MESH_SOL][feaTerm] = new CFEAMeshElasticity(nDim, nDim, geometry[MESH_0]->GetnElem(), config);

  }  // end "per-thread" allocation loop
}

void CDriver::FinalizeNumerics(CNumerics***** numerics, CSolver***, CGeometry**, CConfig* config,
                               unsigned short valIInst) {
  for (unsigned short iMGlevel = 0; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
    for (unsigned int iSol = 0; iSol < MAX_SOLS; iSol++) {
      for (unsigned int iTerm = 0; iTerm < MAX_TERMS * omp_get_max_threads(); iTerm++) {
        delete numerics[valIInst][iMGlevel][iSol][iTerm];
      }
      delete[] numerics[valIInst][iMGlevel][iSol];
    }
    delete[] numerics[valIInst][iMGlevel];
  }
  delete[] numerics[valIInst];
}

void CDriver::PreprocessIteration(CConfig* config, CIteration*& iteration) const {
  SU2_ZONE_SCOPED

  if (rank == MASTER_NODE)
    cout << endl
         << "------------------- Iteration Preprocessing ( Zone " << config->GetiZone() << " ) ------------------"
         << endl;

  iteration = CIterationFactory::CreateIteration(config->GetKindSolver(), config);
}

void CDriver::PreprocessDynamicMesh(CConfig* config, CGeometry** geometry, CSolver*** solver, CIteration* iteration,
                                    CVolumetricMovement*& valGridMovement,
                                    CSurfaceMovement*& valSurfaceMovement) const {
  /*--- Instantiate the geometry movement classes for the solution of unsteady
   flows on dynamic meshes, including rigid mesh transformations, dynamically
   deforming meshes, and preprocessing of harmonic balance. ---*/

  if (!femSolver && (config->GetGridMovement() || (config->GetDirectDiff() == D_DESIGN))) {
    if (rank == MASTER_NODE) cout << "Setting dynamic mesh structure for zone " << iZone + 1 << "." << endl;
    valGridMovement = CVolumetricMovementFactory::CreateCVolumetricMovement(geometry[MESH_0], config);

    if (valSurfaceMovement == nullptr) valSurfaceMovement = new CSurfaceMovement();

    valSurfaceMovement->CopyBoundary(geometry[MESH_0], config);
    if (config->GetTimeMarching() == TimeMarching::HARMONIC_BALANCE) {
      if (rank == MASTER_NODE) cout << endl << "Instance " << iInst + 1 << ":" << endl;
      iteration->SetGridMovement(geometry, valSurfaceMovement, valGridMovement, solver, config, 0, iInst);
    }
  }

  if (config->GetDirectDiff() == D_DESIGN) {
    if (rank == MASTER_NODE) cout << "Setting surface/volume derivatives." << endl;

    /*--- Set the surface derivatives, i.e. the derivative of the surface mesh nodes with respect to the design
     * variables ---*/

    valSurfaceMovement->SetSurfaceDerivative(geometry[MESH_0], config);

    /*--- Call the volume deformation routine with derivative mode enabled.
       This computes the derivative of the volume mesh with respect to the surface nodes ---*/

    valGridMovement->SetVolumeDeformation(geometry[MESH_0], config, true, true);

    /*--- Update the multi-grid structure to propagate the derivative information to the coarser levels ---*/

    CGeometry::UpdateGeometry(geometry, config);
  }
}

void CDriver::InitializeInterface(CConfig** config, CSolver***** solver, CGeometry**** geometry,
                                  unsigned short** valInterfaceTypes, CInterface*** interface,
                                  vector<vector<unique_ptr<CInterpolator>>>& interpolation) {
  /*--- Setup interpolation and transfer for all possible donor/target pairs. ---*/

  for (auto target = 0u; target < nZone; target++) {
    for (auto donor = 0u; donor < nZone; donor++) {
      /*--- Aliases to make code less verbose. ---*/
      auto& interfaceType = valInterfaceTypes[donor][target];

      if (donor == target) {
        interfaceType = ZONES_ARE_EQUAL;
        continue;
      }
      interfaceType = NO_TRANSFER;

      /*--- If there is a common interface setup the interpolation and transfer. ---*/
      if (!CInterpolator::CheckZonesInterface(config[donor], config[target])) {
        interfaceType = NO_COMMON_INTERFACE;
      } else {
        /*--- Begin the creation of the communication pattern among zones. ---*/

        if (rank == MASTER_NODE) cout << "From zone " << donor << " to zone " << target << ":" << endl;

        /*--- Setup the interpolation. ---*/

        if (!config[donor]->GetBoolTurbomachinery()) {
          interpolation[donor][target] = unique_ptr<CInterpolator>(CInterpolatorFactory::CreateInterpolator(
              geometry, config, interpolation[target][donor].get(), donor, target, false));
          if (rank == MASTER_NODE) cout << " Transferring ";
        }

        /*--- Helpers with logic to create CHT interfaces. ---*/

        auto getChtInterfaceType = [donor, target, config](bool heatDonor, bool heatTarget) {
          if (heatDonor && heatTarget) return CONJUGATE_HEAT_SS;

          const auto fluidZone = heatTarget ? donor : target;
          if (config[fluidZone]->GetEnergyEquation() ||
              config[fluidZone]->GetKindRegime() == EnumRegime::COMPRESSIBLE ||
              config[fluidZone]->GetKindFluidModel() == EnumFluidmodel::FLUID_FLAMELET) {
            return heatTarget ? CONJUGATE_HEAT_FS : CONJUGATE_HEAT_SF;
          } else if (config[fluidZone]->GetWeaklyCoupledHeat()) {
            return heatTarget ? CONJUGATE_HEAT_WEAKLY_FS : CONJUGATE_HEAT_WEAKLY_SF;
          }
          return NO_TRANSFER;
        };

        auto makeChtInterface = [&](const auto type) {
          if (type != NO_TRANSFER) {
            if (rank == MASTER_NODE) cout << " Conjugate heat variables." << endl;
            return new CConjugateHeatInterface(4, 0);
          }
          if (rank == MASTER_NODE) cout << " NO heat variables." << endl;
          return static_cast<CConjugateHeatInterface*>(nullptr);
        };

        /*--- The type of variables transferred depends on the donor/target physics. ---*/

        const bool heatTarget = config[target]->GetHeatProblem();
        const bool fluidTarget = config[target]->GetFluidProblem();
        const bool structuralTarget = config[target]->GetStructuralProblem();

        const bool heatDonor = config[donor]->GetHeatProblem();
        const bool fluidDonor = config[donor]->GetFluidProblem();
        const bool structuralDonor = config[donor]->GetStructuralProblem();

        /*--- Initialize the appropriate transfer strategy. ---*/

        if (fluidDonor && structuralTarget) {
          interfaceType = FLOW_TRACTION;
          auto nConst = 2;
          bool conservative = config[target]->GetConservativeInterpolation();
          if (!config[ZONE_0]->GetDiscreteAdjoint()) {
            interface[donor][target] = new CFlowTractionInterface(nDim, nConst, config[donor], conservative);
          } else {
            interface[donor][target] = new CDiscAdjFlowTractionInterface(nDim, nConst, config[donor], conservative);
          }
          if (rank == MASTER_NODE) cout << "fluid " << (conservative ? "forces." : "tractions.") << endl;

          if (config[target]->GetWeaklyCoupledHeat()) {
            interface[donor][target]->nextInterfaceType = getChtInterfaceType(false, true);
            interface[donor][target]->nextInterface = makeChtInterface(interface[donor][target]->nextInterfaceType);
          }
        } else if (structuralDonor && (fluidTarget || heatTarget)) {
          if (solverContainer[target][INST_0][MESH_0][MESH_SOL] == nullptr) {
            SU2_MPI::Error(
                "Mesh deformation was not correctly specified for the fluid/heat zone.\n"
                "Use DEFORM_MESH=YES, and setup MARKER_DEFORM_MESH=(...)",
                CURRENT_FUNCTION);
          }
          interfaceType = BOUNDARY_DISPLACEMENTS;
          const auto nVar = config[donor]->GetTimeDomain() ? 2 * nDim : nDim;
          interface[donor][target] = new CDisplacementsInterface(nVar, 0);
          if (rank == MASTER_NODE) cout << "boundary displacements from the structural solver." << endl;

          if (fluidTarget && config[donor]->GetWeaklyCoupledHeat()) {
            interface[donor][target]->nextInterfaceType = getChtInterfaceType(true, false);
            interface[donor][target]->nextInterface = makeChtInterface(interface[donor][target]->nextInterfaceType);
          }
        } else if (fluidDonor && fluidTarget) {
          /*--- Interface handling for turbomachinery applications. ---*/
          if (config[donor]->GetBoolTurbomachinery()) {
            auto interfaceIndex = donor + target;  // Here we assume that the interfaces at each side are the same kind
            switch (config[donor]->GetKindTurboInterface(interfaceIndex)) {
              case TurboInterfaceKind::MIXING_PLANE: {
                interpolation[donor][target] = unique_ptr<CInterpolator>(CInterpolatorFactory::CreateInterpolator(
                    geometry, config, interpolation[target][donor].get(), donor, target, true));
                string fname = "TURBOMACHINERY/Mixing_Plane_Interpolator_Donor_" + to_string(donor) + "_Target_" +
                               to_string(target) + ".dat";
                interpolation[donor][target]->WriteInterpolationDetails(fname, config);
                if (rank == MASTER_NODE) cout << " Transferring ";
                interfaceType = MIXING_PLANE;
                auto nVar = solver[donor][INST_0][MESH_0][FLOW_SOL]->GetnVar();
                interface[donor][target] = new CMixingPlaneInterface(nVar, 0);
                if (rank == MASTER_NODE)
                  cout << " Using a mixing-plane interface from donor zone " << donor << " to target zone " << target
                       << "." << endl;
                break;
              }
              case TurboInterfaceKind::FROZEN_ROTOR: {
                interpolation[donor][target] = unique_ptr<CInterpolator>(CInterpolatorFactory::CreateInterpolator(
                    geometry, config, interpolation[target][donor].get(), donor, target, false));
                if (rank == MASTER_NODE) cout << " Transferring ";
                interfaceType = SLIDING_INTERFACE;
                auto nVar = solver[donor][INST_0][MESH_0][FLOW_SOL]->GetnPrimVar();
                interface[donor][target] = new CSlidingInterface(nVar, 0);
                if (rank == MASTER_NODE)
                  cout << " Using a fluid interface interface from donor zone " << donor << " to target zone " << target
                       << "." << endl;
              }
            }
          } else {
            interfaceType = SLIDING_INTERFACE;
            auto nVar = solver[donor][INST_0][MESH_0][FLOW_SOL]->GetnPrimVar();
            interface[donor][target] = new CSlidingInterface(nVar, 0);
            if (rank == MASTER_NODE) cout << " Sliding interface." << endl;
          }
        } else if (heatDonor || heatTarget) {
          interfaceType = getChtInterfaceType(heatDonor, heatTarget);
          interface[donor][target] = makeChtInterface(interfaceType);
        } else {
          if (solver[donor][INST_0][MESH_0][FLOW_SOL] == nullptr)
            SU2_MPI::Error("Could not determine the number of variables for transfer.", CURRENT_FUNCTION);

          interfaceType = CONSERVATIVE_VARIABLES;
          auto nVar = solver[donor][INST_0][MESH_0][FLOW_SOL]->GetnVar();
          interface[donor][target] = new CConservativeVarsInterface(nVar, 0);
          if (rank == MASTER_NODE) cout << " Generic conservative variables." << endl;
        }
      }
    }
  }
}

void CDriver::PreprocessStaticMesh(const CConfig* config, CGeometry** geometry) {
  SU2_ZONE_SCOPED

  unsigned short iMGlevel, iMGfine;

  unsigned short iZone = config->GetiZone();

  if (!femSolver) {
    if (config->GetnMarkerMoving() > 0) {
      /*--- Fixed wall velocities: set the grid velocities only one time
       before the first iteration flow solver. ---*/
      if (rank == MASTER_NODE) cout << endl << " Setting the moving wall velocities." << endl;

      geometry[MESH_0]->SetWallVelocity(config, true);

      /*--- Update the grid velocities on the coarser multigrid levels after
        setting the moving wall velocities for the finest mesh. ---*/
      for (iMGlevel = 1; iMGlevel <= config->GetnMGLevels(); iMGlevel++) {
        iMGfine = iMGlevel - 1;
        geometry[iMGlevel]->SetRestrictedGridVelocity(geometry[iMGfine]);
      }
    }
  } else {
    /*--- Carry out a dynamic cast to CMeshFEM_DG, such that it is not needed to
         define all virtual functions in the base class CGeometry. ---*/
    auto* dgMesh = dynamic_cast<CMeshFEMDG*>(geometry[MESH_0]);

    /*--- Initialize the static mesh movement, if necessary. ---*/
    const unsigned short kindGridMovement = config->GetKindGridMovement();
    const bool initStaticMovement =
        (config->GetGridMovement() && (kindGridMovement == MOVING_WALL || kindGridMovement == ROTATING_FRAME ||
                                       kindGridMovement == STEADY_TRANSLATION));

    if (initStaticMovement) {
      if (rank == MASTER_NODE) cout << "Initialize Static Mesh Movement" << endl;
      dgMesh->InitStaticMeshMovement(config, kindGridMovement, iZone);
    }
  }
}

void CDriver::PreprocessOutput(CConfig** config, CConfig* valDriverConfig, COutput**& output,
                               COutput*& valDriverOutput) {
  SU2_ZONE_SCOPED

  /*--- Definition of the output class (one for each zone). The output class
   manages the writing of all restart, volume solution, surface solution,
   surface comma-separated value, and convergence history files (both in serial
   and in parallel). ---*/

  for (iZone = 0; iZone < nZone; iZone++) {
    if (rank == MASTER_NODE)
      cout << endl << "-------------------- Output Preprocessing ( Zone " << iZone << " ) --------------------" << endl;

    MainSolver kindSolver = config[iZone]->GetKindSolver();

    output[iZone] = COutputFactory::CreateOutput(kindSolver, config[iZone], nDim);

    /*--- If dry-run is used, do not open/overwrite history file. ---*/
    output[iZone]->PreprocessHistoryOutput(config[iZone], !dryRun);

    output[iZone]->PreprocessVolumeOutput(config[iZone]);
  }

  if (valDriverConfig->GetMultizoneProblem()) {
    if (rank == MASTER_NODE)
      cout << endl << "------------------- Output Preprocessing ( Multizone ) ------------------" << endl;

    valDriverOutput = COutputFactory::CreateMultizoneOutput(valDriverConfig, config, nDim);

    valDriverOutput->PreprocessMultizoneHistoryOutput(output, config, valDriverConfig, !dryRun);
  }

  /*--- Check for an unsteady restart. Update ExtIter if necessary. ---*/
  if (configContainer[ZONE_0]->GetTimeDomain() && configContainer[ZONE_0]->GetRestart())
    timeIter = configContainer[ZONE_0]->GetRestartIter();
}

void CDriver::PreprocessTurboVertex(CConfig** config, CGeometry**** geometry, CSolver***** solver,
                                    CInterface*** interface, CIteration*** iteration, bool dummy) {
  unsigned short nSpanMax = 0;
  mixingplane = config[ZONE_0]->GetBoolMixingPlaneInterface();

  /*--- Create turbovertex structure ---*/
  if (rank == MASTER_NODE) cout << endl << "Initialize Turbo Vertex Structure." << endl;
  for (iZone = 0; iZone < nZone; iZone++) {
    if (config[iZone]->GetBoolTurbomachinery()) {
      geometry[iZone][INST_0][MESH_0]->ComputeNSpan(config[iZone], iZone, INFLOW, true);
      geometry[iZone][INST_0][MESH_0]->ComputeNSpan(config[iZone], iZone, OUTFLOW, true);
      if (rank == MASTER_NODE)
        cout << "Number of span-wise sections in Zone " << iZone << ": " << config[iZone]->GetnSpanWiseSections() << "."
             << endl;
      if (config[iZone]->GetnSpanWiseSections() > nSpanMax) {
        nSpanMax = config[iZone]->GetnSpanWiseSections();
      }

      config[nZone - 1]->SetnSpanIZones(config[iZone]->GetnSpanWiseSections(), iZone);

      geometry[iZone][INST_0][MESH_0]->SetTurboVertex(config[iZone], iZone, INFLOW, true);
      geometry[iZone][INST_0][MESH_0]->SetTurboVertex(config[iZone], iZone, OUTFLOW, true);
    }
  }

  /*--- Set maximum number of Span among all zones ---*/
  for (iZone = 0; iZone < nZone; iZone++) {
    if (config[iZone]->GetBoolTurbomachinery()) {
      config[iZone]->SetnSpanMaxAllZones(nSpanMax);
    }
  }
  if (rank == MASTER_NODE) cout << "Max number of span-wise sections among all zones: " << nSpanMax << "." << endl;
}

void CDriver::PreprocessTurbomachinery(CConfig** config, CGeometry**** geometry, CSolver***** solver,
                                       CInterface*** interface, CIteration*** iteration, bool dummy) {
  unsigned short donorZone, targetZone;
  bool restart = (config[ZONE_0]->GetRestart() || config[ZONE_0]->GetRestartFlow());
  mixingplane = config[ZONE_0]->GetBoolMixingPlaneInterface();
  bool discreteAdjoint = config[ZONE_0]->GetDiscreteAdjoint();
  su2double areaIn, areaOut, nBlades, flowAngleIn, flowAngleOut;

  // TODO(turbo): make it general for turbo HB
  if (rank == MASTER_NODE) cout << "Compute inflow and outflow average geometric quantities." << endl;
  for (iZone = 0; iZone < nZone; iZone++) {
    geometry[iZone][INST_0][MESH_0]->SetAvgTurboValue(config[iZone], iZone, INFLOW, true);
    geometry[iZone][INST_0][MESH_0]->SetAvgTurboValue(config[iZone], iZone, OUTFLOW, true);
    geometry[iZone][INST_0][MESH_0]->GatherInOutAverageValues(config[iZone], true);
  }

  if (rank == MASTER_NODE) cout << "Initialize solver containers for average quantities." << endl;
  if (!dummy) {
    for (iZone = 0; iZone < nZone; iZone++) {
      solver[iZone][INST_0][MESH_0][FLOW_SOL]->InitTurboContainers(geometry[iZone][INST_0][MESH_0], config, iZone);
    }
  }

  if (mixingplane) {
    if (rank == MASTER_NODE) cout << "Set span-wise sections between zones on Mixing-Plane interface." << endl;
    for (donorZone = 0; donorZone < nZone; donorZone++) {
      for (targetZone = 0; targetZone < nZone; targetZone++) {
        if (interfaceContainer[donorZone][targetZone] != nullptr) {
          interface[donorZone][targetZone]->SetSpanWiseLevels(config[donorZone], config[targetZone]);
        }
      }
    }
  }

  /*--- Transfer number of blade to ZONE_0 to correctly compute turbo performance---*/
  for (iZone = 1; iZone < nZone; iZone++) {
    nBlades = config[iZone]->GetnBlades(iZone);
    config[ZONE_0]->SetnBlades(iZone, nBlades);
  }

  if (rank == MASTER_NODE && !dummy) {
    for (iZone = 0; iZone < nZone; iZone++) {
      areaIn = geometry[iZone][INST_0][MESH_0]->GetSpanAreaIn(iZone, config[iZone]->GetnSpanWiseSections());
      areaOut = geometry[iZone][INST_0][MESH_0]->GetSpanAreaOut(iZone, config[iZone]->GetnSpanWiseSections());
      nBlades = config[iZone]->GetnBlades(iZone);
      cout << "Inlet area for Row " << iZone + 1 << ": " << areaIn * 10000.0 << " cm^2." << endl;
      cout << "Oulet area for Row " << iZone + 1 << ": " << areaOut * 10000.0 << " cm^2." << endl;
      cout << "Recomputed number of blades for Row " << iZone + 1 << ": " << nBlades << "." << endl;
    }
  }

  if (!restart && !discreteAdjoint) {
    if (rank == MASTER_NODE) cout << "Initialize turbomachinery solution quantities." << endl;
    for (iZone = 0; iZone < nZone; iZone++) {
      solver[iZone][INST_0][MESH_0][FLOW_SOL]->SetFreeStreamTurboSolution(config[iZone]);
    }
  }

  if (dummy) return;  // No need to go further for a dummy run
  if (rank == MASTER_NODE) cout << "Initialize inflow and outflow average solution quantities." << endl;
  for (iZone = 0; iZone < nZone; iZone++) {
    solver[iZone][INST_0][MESH_0][FLOW_SOL]->PreprocessAverage(solver[iZone][INST_0][MESH_0],
                                                               geometry[iZone][INST_0][MESH_0], config[iZone], INFLOW);
    solver[iZone][INST_0][MESH_0][FLOW_SOL]->PreprocessAverage(solver[iZone][INST_0][MESH_0],
                                                               geometry[iZone][INST_0][MESH_0], config[iZone], OUTFLOW);
    solver[iZone][INST_0][MESH_0][FLOW_SOL]->TurboAverageProcess(
        solver[iZone][INST_0][MESH_0], geometry[iZone][INST_0][MESH_0], config[iZone], INFLOW);
    solver[iZone][INST_0][MESH_0][FLOW_SOL]->TurboAverageProcess(
        solver[iZone][INST_0][MESH_0], geometry[iZone][INST_0][MESH_0], config[iZone], OUTFLOW);
    solver[iZone][INST_0][MESH_0][FLOW_SOL]->GatherInOutAverageValues(config[iZone], geometry[iZone][INST_0][MESH_0]);
    if (rank == MASTER_NODE) {
      flowAngleIn =
          solver[iZone][INST_0][MESH_0][FLOW_SOL]->GetTurboVelocityIn(iZone, config[iZone]->GetnSpanWiseSections())[1];
      flowAngleIn /=
          solver[iZone][INST_0][MESH_0][FLOW_SOL]->GetTurboVelocityIn(iZone, config[iZone]->GetnSpanWiseSections())[0];
      flowAngleIn = atan(flowAngleIn) * 180.0 / PI_NUMBER;
      cout << "Inlet flow angle for Row " << iZone + 1 << ": " << flowAngleIn << "°." << endl;
      flowAngleOut =
          solver[iZone][INST_0][MESH_0][FLOW_SOL]->GetTurboVelocityOut(iZone, config[iZone]->GetnSpanWiseSections())[1];
      flowAngleOut /=
          solver[iZone][INST_0][MESH_0][FLOW_SOL]->GetTurboVelocityOut(iZone, config[iZone]->GetnSpanWiseSections())[0];
      flowAngleOut = atan(flowAngleOut) * 180.0 / PI_NUMBER;
      cout << "Outlet flow angle for Row " << iZone + 1 << ": " << flowAngleOut << "°." << endl;
    }
  }
}

CDriver::~CDriver() = default;

void CDriver::PrintDirectResidual(RECORDING kindRecording) {
  SU2_ZONE_SCOPED

  if (rank != MASTER_NODE || kindRecording != RECORDING::SOLUTION_VARIABLES) return;

  const bool multizone = configContainer[ZONE_0]->GetMultizoneProblem();
  const unsigned short fieldWidth = 25;

  /*--- Table for Residual Values ---*/
  PrintingToolbox::CTablePrinter residualTable(&std::cout);
  residualTable.SetPrecision(configContainer[ZONE_0]->GetOutputPrecision());
  residualTable.SetAlign(PrintingToolbox::CTablePrinter::RIGHT);

  std::cout << "\n-- Direct Residual Summary:" << std::endl;

  /*--- Setup table columns ---*/
  residualTable.AddColumn("Residual", fieldWidth);
  residualTable.AddColumn("log10(RMS)", fieldWidth);
  residualTable.PrintHeader();

  /*--- Loop through each zone ---*/
  for (unsigned short iZone = 0; iZone < nZone; iZone++) {
    auto solvers = solverContainer[iZone][INST_0][MESH_0];
    auto configs = configContainer[iZone];

    /*--- Print zone header ---*/
    if (multizone) {
      residualTable << "ZONE " + std::to_string(iZone) << "";
      residualTable.PrintFooter();
    }

    /*--- Fluid or FEM-Flow Problems ---*/
    if (configs->GetFluidProblem() || configs->GetFEMSolver()) {
      /*--- Flow residuals ---*/
      for (unsigned short iVar = 0; iVar < solvers[FLOW_SOL]->GetnVar(); iVar++) {
        std::string varName = "rms_Flow[" + std::to_string(iVar) + "]";
        residualTable << varName << log10(solvers[FLOW_SOL]->GetResRMS(iVar));
      }

      /*--- Turbulence residuals ---*/
      if (configs->GetKindTurbModel() != TurbModel::NONE && !configs->GetFrozenViscDisc()) {
        for (unsigned short iVar = 0; iVar < solvers[TURB_SOL]->GetnVar(); iVar++) {
          std::string varName = "rms_Turb[" + std::to_string(iVar) + "]";
          residualTable << varName << log10(solvers[TURB_SOL]->GetResRMS(iVar));
        }
      }

      /*--- Species residuals ---*/
      if (configs->GetKindSpeciesModel() != SpeciesModel::NONE) {
        for (unsigned short iVar = 0; iVar < solvers[SPECIES_SOL]->GetnVar(); iVar++) {
          std::string varName = "rms_Spec[" + std::to_string(iVar) + "]";
          residualTable << varName << log10(solvers[SPECIES_SOL]->GetResRMS(iVar));
        }
      }

      /*--- Heat residuals (weakly coupled) ---*/
      if (!multizone && configs->GetWeaklyCoupledHeat()) {
        residualTable << "rms_Heat[0]" << log10(solvers[HEAT_SOL]->GetResRMS(0));
      }

      /*--- Radiation residuals ---*/
      if (configs->AddRadiation()) {
        residualTable << "rms_Rad[0]" << log10(solvers[RAD_SOL]->GetResRMS(0));
      }

    }
    /*--- Structural Problems ---*/
    else if (configs->GetStructuralProblem()) {
      if (configs->GetGeometricConditions() == StructDeformation::LARGE) {
        residualTable << "UTOL-A" << log10(solvers[FEA_SOL]->GetResFEM(0));
        residualTable << "RTOL-A" << log10(solvers[FEA_SOL]->GetResFEM(1));
        residualTable << "ETOL-A" << log10(solvers[FEA_SOL]->GetResFEM(2));
      } else {
        residualTable << "RMS Ux" << log10(solvers[FEA_SOL]->GetResFEM(0));
        residualTable << "RMS Uy" << log10(solvers[FEA_SOL]->GetResFEM(1));
        if (nDim == 3) {
          residualTable << "RMS Uz" << log10(solvers[FEA_SOL]->GetResFEM(2));
        }
      }

    }
    /*--- Heat Problems ---*/
    else if (configs->GetHeatProblem()) {
      residualTable << "rms_Heat[0]" << log10(solvers[HEAT_SOL]->GetResRMS(0));

    } else {
      SU2_MPI::Error("Invalid KindSolver for CDiscAdj-MultiZone/SingleZone-Driver.", CURRENT_FUNCTION);
    }

    /*--- Print zone footer ---*/
    if (multizone) {
      residualTable.PrintFooter();
    }
  }

  /*--- Print final footer for single zone ---*/
  if (!multizone) {
    residualTable.PrintFooter();
  }
}

CFluidDriver::CFluidDriver(char* confFile, unsigned short valNZone, SU2_Comm mpiCommunicator)
    : CDriver(confFile, valNZone, mpiCommunicator, false) {
  SU2_ZONE_SCOPED
  maxIter = configContainer[ZONE_0]->GetnInnerIter();
}

CFluidDriver::~CFluidDriver() = default;

void CFluidDriver::StartSolver() {
  SU2_ZONE_SCOPED

  /*--- Main external loop of the solver. Within this loop, each iteration ---*/

  if (rank == MASTER_NODE) {
    cout << endl << "------------------------------ Begin Solver -----------------------------" << endl;
  }

  unsigned long iter = 0;
  while (iter < maxIter) {
    /*--- Perform some external iteration preprocessing. ---*/

    Preprocess(iter);

    /*--- Perform a dynamic mesh update if required. ---*/
    /*--- For the Disc.Adj. of a case with (rigidly) moving grid, the appropriate
          mesh cordinates are read from the restart files. ---*/
    if (!femSolver && !(configContainer[ZONE_0]->GetGridMovement() && configContainer[ZONE_0]->GetDiscreteAdjoint())) {
      DynamicMeshUpdate(iter);
    }

    /*--- Run a single iteration of the problem (fluid, elasticity, heat, ...). ---*/

    Run();

    /*--- Update the solution for dual time stepping strategy ---*/

    Update();

    /*--- Terminate the simulation if only the Jacobian must be computed. ---*/
    if (configContainer[ZONE_0]->GetJacobianSpatialDiscretizationOnly()) break;

    /*--- Monitor the computations after each iteration. ---*/

    Monitor(iter);

    /*--- Output the solution in files. ---*/

    Output(iter);

    /*--- If the convergence criteria has been met, terminate the simulation. ---*/

    if (stopCalc) break;

    iter++;
  }
}

void CFluidDriver::Preprocess(unsigned long iter) {
  SU2_ZONE_SCOPED

  /*--- Set the value of the external iteration and physical time. ---*/

  for (iZone = 0; iZone < nZone; iZone++) {
    configContainer[iZone]->SetInnerIter(iter);
    if (configContainer[iZone]->GetTimeMarching() != TimeMarching::STEADY)
      configContainer[iZone]->SetPhysicalTime(static_cast<su2double>(iter) *
                                              configContainer[iZone]->GetDeltaUnstTimeND());
    else
      configContainer[iZone]->SetPhysicalTime(0.0);
  }

  /*--- Set the initial condition for EULER/N-S/RANS and for a non FSI simulation ---*/

  if (!fsi) {
    for (iZone = 0; iZone < nZone; iZone++) {
      if (configContainer[iZone]->GetFluidProblem()) {
        for (iInst = 0; iInst < nInst[iZone]; iInst++) {
          solverContainer[iZone][iInst][MESH_0][FLOW_SOL]->SetInitialCondition(
              geometryContainer[iZone][INST_0], solverContainer[iZone][iInst], configContainer[iZone], iter);
          if (configContainer[iZone]->GetKindSpeciesModel() != SpeciesModel::NONE)
            solverContainer[iZone][iInst][MESH_0][SPECIES_SOL]->SetInitialCondition(
                geometryContainer[iZone][INST_0], solverContainer[iZone][iInst], configContainer[iZone], iter);
        }
      }
    }
  }
}

void CFluidDriver::Run() {
  SU2_ZONE_SCOPED

  unsigned short iZone, jZone;
  unsigned long intIter, nIntIter;
  bool unsteady;

  /*--- Run a single iteration of a multi-zone problem by looping over all
   zones and executing the iterations. Note that data transers between zones
   and other intermediate procedures may be required. ---*/

  unsteady = (configContainer[MESH_0]->GetTimeMarching() == TimeMarching::DT_STEPPING_1ST) ||
             (configContainer[MESH_0]->GetTimeMarching() == TimeMarching::DT_STEPPING_2ND);

  /*--- Zone preprocessing ---*/

  for (iZone = 0; iZone < nZone; iZone++)
    iterationContainer[iZone][INST_0]->Preprocess(outputContainer[iZone], integrationContainer, geometryContainer,
                                                  solverContainer, numericsContainer, configContainer, surfaceMovement,
                                                  gridMovement, ffdBox, iZone, INST_0);

  /*--- Updating zone interface communication patterns,
   needed only for unsteady simulation since for steady problems
   this is done once in the interpolator_container constructor
   at the beginning of the computation ---*/

  if (unsteady) {
    for (iZone = 0; iZone < nZone; iZone++) {
      for (jZone = 0; jZone < nZone; jZone++)
        if (jZone != iZone && interpolatorContainer[iZone][jZone] != nullptr)
          interpolatorContainer[iZone][jZone]->SetTransferCoeff(geometryContainer, configContainer);
    }
  }

  /*--- Begin Unsteady pseudo-time stepping internal loop, if not unsteady it does only one step --*/

  if (unsteady)
    nIntIter = configContainer[MESH_0]->GetnInnerIter();
  else
    nIntIter = 1;

  for (intIter = 0; intIter < nIntIter; intIter++) {
    /*--- At each pseudo time-step updates transfer data ---*/
    for (iZone = 0; iZone < nZone; iZone++)
      for (jZone = 0; jZone < nZone; jZone++)
        if (jZone != iZone && interfaceContainer[iZone][jZone] != nullptr) TransferData(iZone, jZone);

    /*--- For each zone runs one single iteration ---*/

    for (iZone = 0; iZone < nZone; iZone++) {
      configContainer[iZone]->SetInnerIter(intIter);
      iterationContainer[iZone][INST_0]->Iterate(outputContainer[iZone], integrationContainer, geometryContainer,
                                                 solverContainer, numericsContainer, configContainer, surfaceMovement,
                                                 gridMovement, ffdBox, iZone, INST_0);
    }

    /// TODO: Check convergence in each zone.
  }
}

void CFluidDriver::TransferData(unsigned short donorZone, unsigned short targetZone) {
  SU2_ZONE_SCOPED

  auto broadcastData = [&](unsigned int solIdx) {
    interfaceContainer[donorZone][targetZone]->BroadcastData(
        *interpolatorContainer[donorZone][targetZone].get(), solverContainer[donorZone][INST_0][MESH_0][solIdx],
        solverContainer[targetZone][INST_0][MESH_0][solIdx], geometryContainer[donorZone][INST_0][MESH_0],
        geometryContainer[targetZone][INST_0][MESH_0], configContainer[donorZone], configContainer[targetZone]);
  };
  broadcastData(FLOW_SOL);

  if (configContainer[targetZone]->GetKindSolver() == MainSolver::RANS) {
    broadcastData(TURB_SOL);
  }
  if (configContainer[targetZone]->GetKindSpeciesModel() != SpeciesModel::NONE) {
    broadcastData(SPECIES_SOL);
  }
}

void CFluidDriver::Update() {
  SU2_ZONE_SCOPED

  for (iZone = 0; iZone < nZone; iZone++)
    iterationContainer[iZone][INST_0]->Update(outputContainer[iZone], integrationContainer, geometryContainer,
                                              solverContainer, numericsContainer, configContainer, surfaceMovement,
                                              gridMovement, ffdBox, iZone, INST_0);
}

void CFluidDriver::DynamicMeshUpdate(unsigned long valTimeIter) {
  SU2_ZONE_SCOPED

  bool harmonicBalance;

  for (iZone = 0; iZone < nZone; iZone++) {
    harmonicBalance = (configContainer[iZone]->GetTimeMarching() == TimeMarching::HARMONIC_BALANCE);
    /*--- Dynamic mesh update ---*/
    if ((configContainer[iZone]->GetGridMovement()) && (!harmonicBalance)) {
      iterationContainer[iZone][INST_0]->SetGridMovement(geometryContainer[iZone][INST_0], surfaceMovement[iZone],
                                                         gridMovement[iZone][INST_0], solverContainer[iZone][INST_0],
                                                         configContainer[iZone], 0, valTimeIter);
    }
  }
}

bool CFluidDriver::Monitor(unsigned long extIter) {
  SU2_ZONE_SCOPED

  /*--- Synchronization point after a single solver iteration. Compute the
   wall clock time required. ---*/

  stopTime = SU2_MPI::Wtime();

  iterCount++;
  usedTime = (stopTime - startTime) + usedTimeCompute;

  /*--- Check whether the current simulation has reached the specified
   convergence criteria, and set StopCalc to true, if so. ---*/

  /// TODO: Get convergence from the output class

  /*--- Set StopCalc to true if max. number of iterations has been reached ---*/

  stopCalc = stopCalc || (extIter == maxIter - 1);

  return stopCalc;
}

void CFluidDriver::Output(unsigned long innerIter) {
  SU2_ZONE_SCOPED

  for (iZone = 0; iZone < nZone; iZone++) {
    const auto inst = configContainer[iZone]->GetiInst();

    for (iInst = 0; iInst < nInst[iZone]; ++iInst) {
      configContainer[iZone]->SetiInst(iInst);
      outputContainer[iZone]->SetResultFiles(geometryContainer[iZone][iInst][MESH_0], configContainer[iZone],
                                             solverContainer[iZone][iInst][MESH_0], innerIter, stopCalc);
    }
    configContainer[iZone]->SetiInst(inst);
  }
}

CHBDriver::CHBDriver(char* confFile, unsigned short valNZone, SU2_Comm mpiCommunicator)
    : CFluidDriver(confFile, valNZone, mpiCommunicator) {
  unsigned short kInst;

  nInstHB = nInst[ZONE_0];

  /*--- allocate dynamic memory for the Harmonic Balance operator ---*/
  d = new su2double*[nInstHB];
  for (kInst = 0; kInst < nInstHB; kInst++) d[kInst] = new su2double[nInstHB];
}

CHBDriver::~CHBDriver() {
  SU2_ZONE_SCOPED

  unsigned short kInst;

  /*--- delete dynamic memory for the Harmonic Balance operator ---*/
  for (kInst = 0; kInst < nInstHB; kInst++) delete[] d[kInst];
  delete[] d;
}

void CHBDriver::Run() {
  SU2_ZONE_SCOPED

  /*--- Run a single iteration of a Harmonic Balance problem. Preprocess all
   all zones before beginning the iteration. ---*/

  for (iInst = 0; iInst < nInstHB; iInst++)
    iterationContainer[ZONE_0][iInst]->Preprocess(outputContainer[ZONE_0], integrationContainer, geometryContainer,
                                                  solverContainer, numericsContainer, configContainer, surfaceMovement,
                                                  gridMovement, ffdBox, ZONE_0, iInst);

  for (iInst = 0; iInst < nInstHB; iInst++)
    iterationContainer[ZONE_0][iInst]->Iterate(outputContainer[ZONE_0], integrationContainer, geometryContainer,
                                               solverContainer, numericsContainer, configContainer, surfaceMovement,
                                               gridMovement, ffdBox, ZONE_0, iInst);

  for (iInst = 0; iInst < nInstHB; iInst++)
    iterationContainer[ZONE_0][iInst]->Monitor(outputContainer[ZONE_0], integrationContainer, geometryContainer,
                                               solverContainer, numericsContainer, configContainer, surfaceMovement,
                                               gridMovement, ffdBox, ZONE_0, iInst);
}

void CHBDriver::Update() {
  SU2_ZONE_SCOPED

  for (iInst = 0; iInst < nInstHB; iInst++) {
    /*--- Compute the harmonic balance terms across all zones ---*/
    SetHarmonicBalance(iInst);
  }

  /*--- Precondition the harmonic balance source terms ---*/
  if (configContainer[ZONE_0]->GetHBPrecondition() == YES) {
    StabilizeHarmonicBalance();
  }

  for (iInst = 0; iInst < nInstHB; iInst++) {
    /*--- Update the harmonic balance terms across all zones ---*/
    iterationContainer[ZONE_0][iInst]->Update(outputContainer[ZONE_0], integrationContainer, geometryContainer,
                                              solverContainer, numericsContainer, configContainer, surfaceMovement,
                                              gridMovement, ffdBox, ZONE_0, iInst);
  }
}

void CHBDriver::SetHarmonicBalance(unsigned short iInst) {
  SU2_ZONE_SCOPED

  unsigned short iVar, jInst, iMGlevel;
  unsigned short nVar = solverContainer[ZONE_0][INST_0][MESH_0][FLOW_SOL]->GetnVar();
  unsigned long iPoint;
  bool implicit = (configContainer[ZONE_0]->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);
  bool adjoint = (configContainer[ZONE_0]->GetContinuousAdjoint());
  if (adjoint) {
    implicit = (configContainer[ZONE_0]->GetKindTimeIntSchemeAdjFlow() == EULER_IMPLICIT);
  }

  unsigned long innerIter = configContainer[ZONE_0]->GetInnerIter();

  /*--- Retrieve values from the config file ---*/
  auto* u = new su2double[nVar];
  auto* uOld = new su2double[nVar];
  auto* psi = new su2double[nVar];
  auto* psiOld = new su2double[nVar];
  auto* source = new su2double[nVar];
  su2double deltaU, deltaPsi;

  /*--- Compute period of oscillation ---*/
  su2double period = configContainer[ZONE_0]->GetHarmonicBalancePeriod();

  /*--- Non-dimensionalize the input period, if necessary.  */
  period /= configContainer[ZONE_0]->GetTimeRef();

  if (innerIter == 0) ComputeHBOperator();

  /*--- Compute various source terms for explicit direct, implicit direct, and adjoint problems ---*/
  /*--- Loop over all grid levels ---*/
  for (iMGlevel = 0; iMGlevel <= configContainer[ZONE_0]->GetnMGLevels(); iMGlevel++) {
    /*--- Loop over each node in the volume mesh ---*/
    for (iPoint = 0; iPoint < geometryContainer[ZONE_0][iInst][iMGlevel]->GetnPoint(); iPoint++) {
      for (iVar = 0; iVar < nVar; iVar++) {
        source[iVar] = 0.0;
      }

      /*--- Step across the columns ---*/
      for (jInst = 0; jInst < nInstHB; jInst++) {
        /*--- Retrieve solution at this node in current zone ---*/
        for (iVar = 0; iVar < nVar; iVar++) {
          if (!adjoint) {
            u[iVar] = solverContainer[ZONE_0][jInst][iMGlevel][FLOW_SOL]->GetNodes()->GetSolution(iPoint, iVar);
            source[iVar] += u[iVar] * d[iInst][jInst];

            if (implicit) {
              uOld[iVar] = solverContainer[ZONE_0][jInst][iMGlevel][FLOW_SOL]->GetNodes()->GetSolutionOld(iPoint, iVar);
              deltaU = u[iVar] - uOld[iVar];
              source[iVar] += deltaU * d[iInst][jInst];
            }

          }

          else {
            psi[iVar] = solverContainer[ZONE_0][jInst][iMGlevel][ADJFLOW_SOL]->GetNodes()->GetSolution(iPoint, iVar);
            source[iVar] += psi[iVar] * d[jInst][iInst];

            if (implicit) {
              psiOld[iVar] =
                  solverContainer[ZONE_0][jInst][iMGlevel][ADJFLOW_SOL]->GetNodes()->GetSolutionOld(iPoint, iVar);
              deltaPsi = psi[iVar] - psiOld[iVar];
              source[iVar] += deltaPsi * d[jInst][iInst];
            }
          }
        }

        /*--- Store sources for current row ---*/
        for (iVar = 0; iVar < nVar; iVar++) {
          if (!adjoint) {
            solverContainer[ZONE_0][iInst][iMGlevel][FLOW_SOL]->GetNodes()->SetHarmonicBalanceSource(iPoint, iVar,
                                                                                                     source[iVar]);
          } else {
            solverContainer[ZONE_0][iInst][iMGlevel][ADJFLOW_SOL]->GetNodes()->SetHarmonicBalanceSource(iPoint, iVar,
                                                                                                        source[iVar]);
          }
        }
      }
    }
  }

  /*--- source term for a turbulence model ---*/
  if (configContainer[ZONE_0]->GetKindSolver() == MainSolver::RANS) {
    /*--- Extra variables needed if we have a turbulence model. ---*/
    unsigned short nVarTurb = solverContainer[ZONE_0][INST_0][MESH_0][TURB_SOL]->GetnVar();
    auto* uTurb = new su2double[nVarTurb];
    auto* sourceTurb = new su2double[nVarTurb];

    /*--- Loop over only the finest mesh level (turbulence is always solved
     on the original grid only). ---*/
    for (iPoint = 0; iPoint < geometryContainer[ZONE_0][INST_0][MESH_0]->GetnPoint(); iPoint++) {
      for (iVar = 0; iVar < nVarTurb; iVar++) sourceTurb[iVar] = 0.0;
      for (jInst = 0; jInst < nInstHB; jInst++) {
        /*--- Retrieve solution at this node in current zone ---*/
        for (iVar = 0; iVar < nVarTurb; iVar++) {
          uTurb[iVar] = solverContainer[ZONE_0][jInst][MESH_0][TURB_SOL]->GetNodes()->GetSolution(iPoint, iVar);
          sourceTurb[iVar] += uTurb[iVar] * d[iInst][jInst];
        }
      }

      /*--- Store sources for current iZone ---*/
      for (iVar = 0; iVar < nVarTurb; iVar++)
        solverContainer[ZONE_0][iInst][MESH_0][TURB_SOL]->GetNodes()->SetHarmonicBalanceSource(iPoint, iVar,
                                                                                               sourceTurb[iVar]);
    }

    delete[] uTurb;
    delete[] sourceTurb;
  }

  delete[] source;
  delete[] u;
  delete[] uOld;
  delete[] psi;
  delete[] psiOld;
}

void CHBDriver::StabilizeHarmonicBalance() {
  SU2_ZONE_SCOPED

  unsigned short i, j, k, iVar, iInst, jInst, iMGlevel;
  unsigned short nVar = solverContainer[ZONE_0][INST_0][MESH_0][FLOW_SOL]->GetnVar();
  unsigned long iPoint;
  bool adjoint = (configContainer[ZONE_0]->GetContinuousAdjoint());

  /*--- Retrieve values from the config file ---*/
  auto* source = new su2double[nInstHB];
  auto* sourceOld = new su2double[nInstHB];
  su2double delta;

  auto** pinv = new su2double*[nInstHB];
  auto** p = new su2double*[nInstHB];
  for (iInst = 0; iInst < nInstHB; iInst++) {
    pinv[iInst] = new su2double[nInstHB];
    p[iInst] = new su2double[nInstHB];
  }

  /*--- Loop over all grid levels ---*/
  for (iMGlevel = 0; iMGlevel <= configContainer[ZONE_0]->GetnMGLevels(); iMGlevel++) {
    /*--- Loop over each node in the volume mesh ---*/
    for (iPoint = 0; iPoint < geometryContainer[ZONE_0][INST_0][iMGlevel]->GetnPoint(); iPoint++) {
      /*--- Get time step for current node ---*/
      delta = solverContainer[ZONE_0][INST_0][iMGlevel][FLOW_SOL]->GetNodes()->GetDeltaTime(iPoint);

      /*--- Setup stabilization matrix for this node ---*/
      for (iInst = 0; iInst < nInstHB; iInst++) {
        for (jInst = 0; jInst < nInstHB; jInst++) {
          if (jInst == iInst) {
            pinv[iInst][jInst] = 1.0 + delta * d[iInst][jInst];
          } else {
            pinv[iInst][jInst] = delta * d[iInst][jInst];
          }
        }
      }

      /*--- Invert stabilization matrix pinv with Gauss elimination---*/

      /*--  A temporary matrix to hold the inverse, dynamically allocated ---*/
      auto** temp = new su2double*[nInstHB];
      for (i = 0; i < nInstHB; i++) {
        temp[i] = new su2double[2 * nInstHB];
      }

      /*---  Copy the desired matrix into the temporary matrix ---*/
      for (i = 0; i < nInstHB; i++) {
        for (j = 0; j < nInstHB; j++) {
          temp[i][j] = pinv[i][j];
          temp[i][nInstHB + j] = 0;
        }
        temp[i][nInstHB + i] = 1;
      }

      su2double maxVal;
      unsigned short maxIdx;

      /*---  Pivot each column such that the largest number possible divides the other rows  ---*/
      for (k = 0; k < nInstHB - 1; k++) {
        maxIdx = k;
        maxVal = abs(temp[k][k]);
        /*---  Find the largest value (pivot) in the column  ---*/
        for (j = k; j < nInstHB; j++) {
          if (abs(temp[j][k]) > maxVal) {
            maxIdx = j;
            maxVal = abs(temp[j][k]);
          }
        }

        /*---  Move the row with the highest value up  ---*/
        for (j = 0; j < (nInstHB * 2); j++) {
          su2double valD = temp[k][j];
          temp[k][j] = temp[maxIdx][j];
          temp[maxIdx][j] = valD;
        }
        /*---  Subtract the moved row from all other rows ---*/
        for (i = k + 1; i < nInstHB; i++) {
          su2double c = temp[i][k] / temp[k][k];
          for (j = 0; j < (nInstHB * 2); j++) {
            temp[i][j] = temp[i][j] - temp[k][j] * c;
          }
        }
      }

      /*---  Back-substitution  ---*/
      for (k = nInstHB - 1; k > 0; k--) {
        if (temp[k][k] != su2double(0.0)) {
          for (int i = k - 1; i > -1; i--) {
            su2double c = temp[i][k] / temp[k][k];
            for (j = 0; j < (nInstHB * 2); j++) {
              temp[i][j] = temp[i][j] - temp[k][j] * c;
            }
          }
        }
      }

      /*---  Normalize the inverse  ---*/
      for (i = 0; i < nInstHB; i++) {
        su2double c = temp[i][i];
        for (j = 0; j < nInstHB; j++) {
          temp[i][j + nInstHB] = temp[i][j + nInstHB] / c;
        }
      }

      /*---  Copy the inverse back to the main program flow ---*/
      for (i = 0; i < nInstHB; i++) {
        for (j = 0; j < nInstHB; j++) {
          p[i][j] = temp[i][j + nInstHB];
        }
      }

      /*---  Delete dynamic template  ---*/
      for (iInst = 0; iInst < nInstHB; iInst++) {
        delete[] temp[iInst];
      }
      delete[] temp;

      /*--- Loop through variables to precondition ---*/
      for (iVar = 0; iVar < nVar; iVar++) {
        /*--- Get current source terms (not yet preconditioned) and zero source array to prepare preconditioning ---*/
        for (iInst = 0; iInst < nInstHB; iInst++) {
          sourceOld[iInst] =
              solverContainer[ZONE_0][iInst][iMGlevel][FLOW_SOL]->GetNodes()->GetHarmonicBalanceSource(iPoint, iVar);
          source[iInst] = 0;
        }

        /*--- Step through columns ---*/
        for (iInst = 0; iInst < nInstHB; iInst++) {
          for (jInst = 0; jInst < nInstHB; jInst++) {
            source[iInst] += p[iInst][jInst] * sourceOld[jInst];
          }

          /*--- Store updated source terms for current node ---*/
          if (!adjoint) {
            solverContainer[ZONE_0][iInst][iMGlevel][FLOW_SOL]->GetNodes()->SetHarmonicBalanceSource(iPoint, iVar,
                                                                                                     source[iInst]);
          } else {
            solverContainer[ZONE_0][iInst][iMGlevel][ADJFLOW_SOL]->GetNodes()->SetHarmonicBalanceSource(iPoint, iVar,
                                                                                                        source[iInst]);
          }
        }
      }
    }
  }

  /*--- Deallocate dynamic memory ---*/
  for (iInst = 0; iInst < nInstHB; iInst++) {
    delete[] p[iInst];
    delete[] pinv[iInst];
  }
  delete[] p;
  delete[] pinv;
  delete[] source;
  delete[] sourceOld;
}

void CHBDriver::ComputeHBOperator() {
  SU2_ZONE_SCOPED

  const complex<su2double> capJ(0.0, 1.0);
  unsigned short i, j, k, iInst;

  auto* omegaHB = new su2double[nInstHB];
  auto** e = new complex<su2double>*[nInstHB];
  auto** einv = new complex<su2double>*[nInstHB];
  auto** dd = new complex<su2double>*[nInstHB];
  for (iInst = 0; iInst < nInstHB; iInst++) {
    e[iInst] = new complex<su2double>[nInstHB];
    einv[iInst] = new complex<su2double>[nInstHB];
    dd[iInst] = new complex<su2double>[nInstHB];
  }

  /*--- Get simualation period from config file ---*/
  su2double period = configContainer[ZONE_0]->GetHarmonicBalancePeriod();

  /*--- Non-dimensionalize the input period, if necessary.      */
  period /= configContainer[ZONE_0]->GetTimeRef();

  /*--- Build the array containing the selected frequencies to solve ---*/
  for (iInst = 0; iInst < nInstHB; iInst++) {
    omegaHB[iInst] = configContainer[ZONE_0]->GetOmegaHB()[iInst];
    omegaHB[iInst] /= configContainer[ZONE_0]->GetOmegaRef();  // TODO: check
  }

  /*--- Build the diagonal matrix of the frequencies dd ---*/
  for (i = 0; i < nInstHB; i++) {
    for (k = 0; k < nInstHB; k++) {
      if (k == i) {
        dd[i][k] = capJ * omegaHB[k];
      }
    }
  }

  /*--- Build the harmonic balance inverse matrix ---*/
  for (i = 0; i < nInstHB; i++) {
    for (k = 0; k < nInstHB; k++) {
      einv[i][k] = complex<su2double>(cos(omegaHB[k] * (i * period / nInstHB))) +
                   capJ * complex<su2double>(sin(omegaHB[k] * (i * period / nInstHB)));
    }
  }

  /*---  Invert inverse harmonic balance einv with Gauss elimination ---*/

  /*--  A temporary matrix to hold the inverse, dynamically allocated ---*/
  auto** temp = new complex<su2double>*[nInstHB];
  for (i = 0; i < nInstHB; i++) {
    temp[i] = new complex<su2double>[2 * nInstHB];
  }

  /*---  Copy the desired matrix into the temporary matrix ---*/
  for (i = 0; i < nInstHB; i++) {
    for (j = 0; j < nInstHB; j++) {
      temp[i][j] = einv[i][j];
      temp[i][nInstHB + j] = 0;
    }
    temp[i][nInstHB + i] = 1;
  }

  su2double maxVal;
  unsigned short maxIdx;

  /*---  Pivot each column such that the largest number possible divides the other rows  ---*/
  for (k = 0; k < nInstHB - 1; k++) {
    maxIdx = k;
    maxVal = abs(temp[k][k]);
    /*---  Find the largest value (pivot) in the column  ---*/
    for (j = k; j < nInstHB; j++) {
      if (abs(temp[j][k]) > maxVal) {
        maxIdx = j;
        maxVal = abs(temp[j][k]);
      }
    }
    /*---  Move the row with the highest value up  ---*/
    for (j = 0; j < (nInstHB * 2); j++) {
      complex<su2double> valD = temp[k][j];
      temp[k][j] = temp[maxIdx][j];
      temp[maxIdx][j] = valD;
    }
    /*---  Subtract the moved row from all other rows ---*/
    for (i = k + 1; i < nInstHB; i++) {
      complex<su2double> c = temp[i][k] / temp[k][k];
      for (j = 0; j < (nInstHB * 2); j++) {
        temp[i][j] = temp[i][j] - temp[k][j] * c;
      }
    }
  }
  /*---  Back-substitution  ---*/
  for (k = nInstHB - 1; k > 0; k--) {
    if (temp[k][k] != complex<su2double>(0.0)) {
      for (int i = k - 1; i > -1; i--) {
        complex<su2double> c = temp[i][k] / temp[k][k];
        for (j = 0; j < (nInstHB * 2); j++) {
          temp[i][j] = temp[i][j] - temp[k][j] * c;
        }
      }
    }
  }
  /*---  Normalize the inverse  ---*/
  for (i = 0; i < nInstHB; i++) {
    complex<su2double> c = temp[i][i];
    for (j = 0; j < nInstHB; j++) {
      temp[i][j + nInstHB] = temp[i][j + nInstHB] / c;
    }
  }
  /*---  Copy the inverse back to the main program flow ---*/
  for (i = 0; i < nInstHB; i++) {
    for (j = 0; j < nInstHB; j++) {
      e[i][j] = temp[i][j + nInstHB];
    }
  }
  /*---  Delete dynamic template  ---*/
  for (i = 0; i < nInstHB; i++) {
    delete[] temp[i];
  }
  delete[] temp;

  /*---  Temporary matrix for performing product  ---*/
  auto** capTemp = new complex<su2double>*[nInstHB];

  /*---  Temporary complex HB operator  ---*/
  auto** dcpx = new complex<su2double>*[nInstHB];

  for (iInst = 0; iInst < nInstHB; iInst++) {
    capTemp[iInst] = new complex<su2double>[nInstHB];
    dcpx[iInst] = new complex<su2double>[nInstHB];
  }

  /*---  Calculation of the HB operator matrix ---*/
  for (int row = 0; row < nInstHB; row++) {
    for (int col = 0; col < nInstHB; col++) {
      for (int inner = 0; inner < nInstHB; inner++) {
        capTemp[row][col] += einv[row][inner] * dd[inner][col];
      }
    }
  }

  unsigned short row, col, inner;

  for (row = 0; row < nInstHB; row++) {
    for (col = 0; col < nInstHB; col++) {
      for (inner = 0; inner < nInstHB; inner++) {
        dcpx[row][col] += capTemp[row][inner] * e[inner][col];
      }
    }
  }

  /*---  Take just the real part of the HB operator matrix ---*/
  for (i = 0; i < nInstHB; i++) {
    for (k = 0; k < nInstHB; k++) {
      d[i][k] = real(dcpx[i][k]);
    }
  }

  /*--- Deallocate dynamic memory ---*/
  for (iInst = 0; iInst < nInstHB; iInst++) {
    delete[] e[iInst];
    delete[] einv[iInst];
    delete[] dd[iInst];
    delete[] capTemp[iInst];
    delete[] dcpx[iInst];
  }
  delete[] e;
  delete[] einv;
  delete[] dd;
  delete[] capTemp;
  delete[] dcpx;
  delete[] omegaHB;
}
