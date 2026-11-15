/*!
 * \file CFEASolver.cpp
 * \brief Main subroutines for solving direct FEM elasticity problems.
 * \author R. Sanchez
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

#include "../../include/solvers/CFEASolver.hpp"
#include "../../include/variables/CFEABoundVariable.hpp"
#include "../../include/numerics/elasticity/CFEAElasticity.hpp"
#include "../../include/numerics/elasticity/CFEALinearElasticity.hpp"
#include "../../include/numerics/elasticity/nonlinear_models.hpp"
#include "../../../Common/include/toolboxes/printing_toolbox.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../include/solvers/CHeatSolver.hpp"
#include <algorithm>

using namespace GeometryToolbox;

CFEASolver::CFEASolver(LinearSolverMode meshDeformMode) : CFEASolverBase(meshDeformMode) {
  SU2_ZONE_SCOPED

  totalCFEA = 0.0;
  wAitkenDyn = 0.0;
  wAitkenDynTn1 = 0.0;

  topolFilterApplied = false;
  elementBased = false;
  initialCalc = true;
}

CFEASolver::CFEASolver(CGeometry* geometry, CConfig* config) : CFEASolverBase(geometry, config) {
  SU2_ZONE_SCOPED

  bool dynamic = config->GetTimeDomain();
  config->SetDeltaUnstTimeND(config->GetDeltaUnstTime());

  /*--- Test whether we consider dielectric elastomers ---*/
  bool deEffects = config->GetDEEffects();

  /*--- A priori we don't have an element-based input file (most of the applications will be like this) ---*/
  elementBased = false;
  topolFilterApplied = false;
  initialCalc = true;
  bodyForces = config->GetGravityForce() || config->GetBodyForce() || config->GetCentrifugalForce();

  /*--- Here is where we assign the kind of each element ---*/

  SU2_OMP_PARALLEL {
    const int offset = omp_get_thread_num() * MAX_FE_KINDS;

    if (nDim == 2) {
      /*--- Basic terms ---*/
      elementContainer[FEA_TERM][EL_TRIA + offset] = new CTRIA1();
      elementContainer[FEA_TERM][EL_QUAD + offset] = new CQUAD4();

      /*--- Initialize temperature ---*/
      elementContainer[FEA_TERM][EL_TRIA + offset]->SetTemperature(config->GetTemperatureFreeStream());
      elementContainer[FEA_TERM][EL_QUAD + offset]->SetTemperature(config->GetTemperatureFreeStream());

      if (deEffects) {
        elementContainer[DE_TERM][EL_TRIA + offset] = new CTRIA1();
        elementContainer[DE_TERM][EL_QUAD + offset] = new CQUAD4();
      }
    } else {
      elementContainer[FEA_TERM][EL_TETRA + offset] = new CTETRA1();
      elementContainer[FEA_TERM][EL_HEXA + offset] = new CHEXA8();
      elementContainer[FEA_TERM][EL_PYRAM + offset] = new CPYRAM5();
      elementContainer[FEA_TERM][EL_PRISM + offset] = new CPRISM6();

      for (const auto el : {EL_TETRA, EL_HEXA, EL_PYRAM, EL_PRISM}) {
        elementContainer[FEA_TERM][el + offset]->SetTemperature(config->GetTemperatureFreeStream());
      }

      if (deEffects) {
        elementContainer[DE_TERM][EL_TETRA + offset] = new CTETRA1();
        elementContainer[DE_TERM][EL_HEXA + offset] = new CHEXA8();
        elementContainer[DE_TERM][EL_PYRAM + offset] = new CPYRAM5();
        elementContainer[DE_TERM][EL_PRISM + offset] = new CPRISM6();
      }
    }
  }
  END_SU2_OMP_PARALLEL

  /*--- Set element properties ---*/
  SetElementProperties(geometry, config);

  totalCFEA = 0.0;
  wAitkenDyn = 0.0;
  wAitkenDynTn1 = 0.0;

  SetFSIConvValue(0, 0.0);
  SetFSIConvValue(1, 0.0);

  nVar = nDim;

  /*--- Define some auxiliary vectors related to the residual ---*/

  residualRMS.resize(nVar, 0.0);
  residualMax.resize(nVar, 0.0);
  pointMax.resize(nVar, 0);
  pointMaxCoord.resize(nVar, nDim) = su2double(0.0);

  /*--- The length of the solution vector depends on whether the problem is static or dynamic ---*/

  string textLine, filename;
  ifstream restartFile;

  /*--- Initialize from zero everywhere ---*/

  std::array<su2double, 3 * MAXNVAR> zeros{};
  nodes = new CFEABoundVariable(zeros.data(), nPoint, nDim, nVar, config);
  SetBaseClassPointerToNodes();

  /*--- Set which points are vertices and allocate boundary data. ---*/

  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++)
    for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      long iVertex = geometry->nodes->GetVertex(iPoint, iMarker);
      if (iVertex >= 0) {
        nodes->SetIsVertex(iPoint, true);
        break;
      }
    }
  static_cast<CFEABoundVariable*>(nodes)->AllocateBoundaryVariables(config);

  if (config->GetRefGeom()) SetReferenceGeometry(geometry, config);
  if (config->GetPrestretch()) SetPrestretch(geometry, config);

  /*--- Initialization of matrix structures ---*/
  if (rank == MASTER_NODE) cout << "Initialize Jacobian structure (Non-Linear Elasticity)." << endl;

  jacobian.Initialize(nPoint, nPointDomain, nVar, nVar, false, geometry, config);

  if (dynamic) {
    massMatrix.Initialize(nPoint, nPointDomain, nVar, nVar, false, geometry, config);
    timeResAux.Initialize(nPoint, nPointDomain, nVar, 0.0);
    timeRes.Initialize(nPoint, nPointDomain, nVar, 0.0);
  }

  /*--- Initialization of linear solver structures ---*/
  linSysSol.Initialize(nPoint, nPointDomain, nVar, 0.0);
  linSysRes.Initialize(nPoint, nPointDomain, nVar, 0.0);
  linSysReact.Initialize(nPoint, nPointDomain, nVar, 0.0);

  /*--- Initialize structures for hybrid-parallel mode. ---*/
  HybridParallelInitialization(geometry);

  /*--- Initialize the value of the total objective function ---*/
  totalOFRefGeom = 0.0;
  totalOFRefNode = 0.0;
  totalOFVolFrac = 1.0;
  totalOFDiscreteness = 0.0;
  totalOFCompliance = 0.0;

  /*--- Initialize the value of the global objective function ---*/
  globalOFRefGeom = 0.0;
  globalOFRefNode = 0.0;

  /*--- Initialize the value of the total gradient for the forward mode ---*/
  totalForwardGradient = 0.0;

  OutputForwardModeGradient(config, true, 0.0, 0.0, 0.0, 0.0);

  /*--- Initialize the BGS residuals in FSI problems. ---*/
  if (config->GetMultizoneResidual()) {
    fsiResidual = 0.0;
    relaxCoeff = 1.0;
    forceCoeff = 1.0;

    residualBGS.resize(nVar, 1.0);
    residualMaxBGS.resize(nVar, 1.0);
    pointMaxBGS.resize(nVar, 0);
    pointMaxCoordBGS.resize(nVar, nDim) = su2double(0.0);
  } else {
    forceCoeff = 1.0;
  }

  /*--- Penalty value - to maintain constant the stiffness in optimization problems - TODO: this has to be improved
   * ---*/
  penaltyValue = 0.0;

  if (size != SINGLE_NODE) {
    vector<unsigned short> essentialMarkers;
    for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
      const auto kindBnd = config->GetMarkerAllKindBC(iMarker);
      if ((kindBnd == CLAMPED_BOUNDARY) || (kindBnd == DISP_DIR_BOUNDARY) || (kindBnd == DISPLACEMENT_BOUNDARY)) {
        essentialMarkers.push_back(iMarker);
      }
    }
    SetVertexEliminationSchedule(geometry, essentialMarkers);
  }

  /*--- Add the solver name. ---*/
  solverName = "FEA";
}

void CFEASolver::InstantiateNumerics(const CGeometry*, CConfig* config, unsigned short iMesh) {
  /*--- The structural problem is only solved on the finest mesh. ---*/
  if (iMesh != MESH_0) return;

  /*--- The material model, the only term for most of the cases. ---*/
  switch (config->GetGeometricConditions()) {
    case StructDeformation::SMALL:
      if (config->GetMaterialModel() != StructModel::LINEAR_ELASTIC) {
        SU2_MPI::Error("Material model does not correspond to geometric conditions.", CURRENT_FUNCTION);
      }
      numericsContainer.Set(FEA_TERM, [&]() { return new CFEALinearElasticity(nDim, nVar, config); });
      break;

    case StructDeformation::LARGE:
      switch (config->GetMaterialModel()) {
        case StructModel::LINEAR_ELASTIC:
          SU2_MPI::Error("Material model does not correspond to geometric conditions.", CURRENT_FUNCTION);
          break;
        case StructModel::NEO_HOOKEAN:
          if (config->GetMaterialCompressibility() != StructCompress::COMPRESSIBLE) {
            SU2_MPI::Error("Material model not implemented.", CURRENT_FUNCTION);
          }
          numericsContainer.Set(FEA_TERM, [&]() { return new CFEMNeoHookeanComp(nDim, nVar, config); });
          break;
        case StructModel::KNOWLES:
          if (config->GetMaterialCompressibility() != StructCompress::NEARLY_INCOMP) {
            SU2_MPI::Error("Material model not implemented.", CURRENT_FUNCTION);
          }
          numericsContainer.Set(FEA_TERM, [&]() { return new CFEMKnowlesNearInc(nDim, nVar, config); });
          break;
        case StructModel::IDEAL_DE:
          if (config->GetMaterialCompressibility() != StructCompress::NEARLY_INCOMP) {
            SU2_MPI::Error("Material model not implemented.", CURRENT_FUNCTION);
          }
          numericsContainer.Set(FEA_TERM, [&]() { return new CFEMIdealDE(nDim, nVar, config); });
          break;
      }
      break;
  }

  /*--- The following terms only make sense for a nonlinear problem. ---*/
  if (config->GetGeometricConditions() != StructDeformation::LARGE) return;

  /*--- The electromechanical effects. ---*/
  if (config->GetDEEffects()) {
    numericsContainer.Set(DE_TERM, [&]() { return new CFEMDielectricElastomer(nDim, nVar, config); });
  }

  /*--- With a properties file, the elements can use any of these material models. ---*/
  ifstream propertiesFile(config->GetFEAFileName());
  if (!propertiesFile.fail()) {
    numericsContainer.Set(MAT_NHCOMP, [&]() { return new CFEMNeoHookeanComp(nDim, nVar, config); });
    numericsContainer.Set(MAT_IDEALDE, [&]() { return new CFEMIdealDE(nDim, nVar, config); });
    numericsContainer.Set(MAT_KNOWLES, [&]() { return new CFEMKnowlesNearInc(nDim, nVar, config); });
  }
}

CFEASolver::~CFEASolver() {
  SU2_ZONE_SCOPED

  if (elementProperties != nullptr) {
    for (unsigned long iElem = 0; iElem < nElement; iElem++) delete elementProperties[iElem];
    delete[] elementProperties;
  }

  delete[] iElemIDe;

  if (lockStrategy) {
    for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) omp_destroy_lock(&updateLocks[iPoint]);
  }

  delete nodes;
}

void CFEASolver::HybridParallelInitialization(CGeometry* geometry) {
  SU2_ZONE_SCOPED
#ifdef HAVE_OMP
  /*--- Get the element coloring. ---*/

  su2double parallelEff = 1.0;
  const auto& coloring = geometry->GetElementColoring(&parallelEff);

  /*--- If the coloring is too bad use lock-guarded accesses
   *    to CSysMatrix/Vector in element loops instead. ---*/
  lockStrategy = parallelEff < COLORING_EFF_THRESH;

  /*--- When using locks force a single color to reduce the color loop overhead. ---*/
  if (lockStrategy && (coloring.GetOuterSize() > 1)) geometry->SetNaturalElementColoring();

  if (!coloring.empty()) {
    /*--- We are not constrained by the color group size when using locks. ---*/
    auto groupSize = static_cast<su2uint>(lockStrategy ? 1ul : geometry->GetElementColorGroupSize());
    auto nColor = coloring.GetOuterSize();
    elemColoring.reserve(nColor);

    for (auto iColor = 0ul; iColor < nColor; ++iColor)
      elemColoring.emplace_back(coloring.InnerIdx(iColor), coloring.GetNumNonZeros(iColor), groupSize);
  }

  su2double minEff = 1.0;
  SU2_MPI::Reduce(&parallelEff, &minEff, 1, MPI_DOUBLE, MPI_MIN, MASTER_NODE, SU2_MPI::GetComm());

  if (minEff < COLORING_EFF_THRESH) {
    cout << "WARNING: The element coloring efficiency was " << minEff << ", a fallback strategy is in use.\n"
         << "         Better performance may be possible by reducing the number of threads per rank." << endl;
  }

  if (lockStrategy) {
    updateLocks.resize(nPoint);
    for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) omp_init_lock(&updateLocks[iPoint]);
  }

  omp_chunk_size = ComputeStaticChunkSize(nPointDomain, omp_get_max_threads(), OMP_MAX_SIZE);
#else
  elemColoring[0] = DummyGridColor<>(nElement);
#endif
}

void CFEASolver::SetElementProperties(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  const bool topologyMode = config->GetTopologyOptimization();

  elementProperties = new CProperty*[nElement];

  /*--- Restart the solution from file information ---*/

  auto filename = config->GetFEAFileName();

  if (rank == MASTER_NODE) cout << "Filename: " << filename << "." << endl;

  ifstream propertiesFile;
  propertiesFile.open(filename);

  /*--- In case there is no file, all elements get the same property (0) ---*/

  if (propertiesFile.fail()) {
    if (rank == MASTER_NODE) {
      cout << "There is no element-based properties file." << endl;
      cout << "The structural domain has uniform properties." << endl;

      if (topologyMode) SU2_MPI::Error("Topology mode requires an element-based properties file.", CURRENT_FUNCTION);
    }

    for (auto iElem = 0ul; iElem < nElement; iElem++) {
      elementProperties[iElem] = new CElementProperty(FEA_TERM, 0, 0, 0);
    }

    elementBased = false;

  } else {
    elementBased = true;

    /*--- In case this is a parallel simulation, we need to perform the global2Local index transformation first. ---*/

    unordered_map<unsigned long, unsigned long> global2Local;

    for (auto iElem = 0ul; iElem < nElement; iElem++) global2Local[geometry->elem[iElem]->GetGlobalIndex()] = iElem;

    /*--- Read all lines in the restart file ---*/

    unsigned long iElemGlobalLocal = 0, iElemGlobal = 0;
    string textLine;

    /*--- The first line is the header ---*/

    getline(propertiesFile, textLine);

    for (iElemGlobal = 0; iElemGlobal < geometry->GetGlobalNElemDomain(); iElemGlobal++) {
      getline(propertiesFile, textLine);

      istringstream pointLine(textLine);

      /*--- Retrieve local index. If this element from the restart file lives
         only on a different processor, the value of iPoint_Local will be -1.
         Otherwise, the local index for this node on the current processor
         will be returned and used to instantiate the vars. ---*/

      auto it = global2Local.find(iElemGlobal);

      if (it != global2Local.end()) {
        auto iElemLocal = it->second;

        unsigned long elProperties[4], index;

        if (config->GetAdvancedFEAElementBased() || topologyMode) {
          pointLine >> index >> elProperties[0] >> elProperties[1] >> elProperties[2] >> elProperties[3];
          elementProperties[iElemLocal] =
              new CElementProperty(elProperties[0], elProperties[1], elProperties[2], elProperties[3]);
        } else {
          pointLine >> index >> elProperties[0];
          elementProperties[iElemLocal] = new CElementProperty(0, elProperties[0], 0, 0);
        }

        /*--- For backwards compatibility we only read a fifth column in topology mode ---*/
        if (topologyMode) {
          su2double elDensity;
          pointLine >> elDensity;
          elementProperties[iElemLocal]->SetDesignDensity(elDensity);
        }

        iElemGlobalLocal++;
      }
    }

    /*--- Detect a wrong solution file ---*/

    if (iElemGlobalLocal != nElement) {
      SU2_MPI::Error("The properties file " + filename +
                         " doesn't match with the mesh file!\n"
                         "It could be empty lines at the end of the file.",
                     CURRENT_FUNCTION);
    }
  }
}

void CFEASolver::SetPrestretch(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  const auto iZone = config->GetiZone();
  const auto nZone = geometry->GetnZone();

  /*--- Restart the solution from file information ---*/

  auto filename = config->GetPrestretchFEMFileName();

  /*--- If multizone, append zone name ---*/
  if (nZone > 1) filename = config->GetMultizoneFileName(filename, iZone, ".dat");

  if (rank == MASTER_NODE) cout << "Filename: " << filename << "." << endl;

  ifstream prestretchFile;
  prestretchFile.open(filename);

  /*--- In case there is no file ---*/

  if (prestretchFile.fail()) {
    SU2_MPI::Error(string("There is no FEM prestretch reference file ") + filename, CURRENT_FUNCTION);
  }

  /*--- Make a global to local map that also covers halo nodes (the one in geometry does not). ---*/

  unordered_map<unsigned long, unsigned long> global2Local;

  for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) global2Local[geometry->nodes->GetGlobalIndex(iPoint)] = iPoint;

  /*--- Read all lines in the restart file ---*/

  unsigned long iPointGlobalLocal = 0, iPointGlobal = 0;
  string textLine;

  /*--- The first line is the header ---*/

  getline(prestretchFile, textLine);

  while (getline(prestretchFile, textLine)) {
    istringstream pointLine(textLine);

    /*--- Retrieve local index. If this node from the restart file lives
     on the current processor, we will load and instantiate the vars. ---*/

    auto it = global2Local.find(iPointGlobal);

    if (it != global2Local.end()) {
      auto iPointLocal = it->second;

      su2double sol[MAXNVAR] = {0.0};
      unsigned long index;

      if (nDim == 2) pointLine >> sol[0] >> sol[1] >> index;
      if (nDim == 3) pointLine >> sol[0] >> sol[1] >> sol[2] >> index;

      for (unsigned short iVar = 0; iVar < nVar; iVar++) nodes->SetPrestretch(iPointLocal, iVar, sol[iVar]);

      iPointGlobalLocal++;
    }
    iPointGlobal++;
  }

  /*--- Detect a wrong solution file ---*/

  if (iPointGlobalLocal != nPoint) {
    SU2_MPI::Error(string("The solution file ") + filename + string(" doesn't match with the mesh file!\n") +
                       string("It could be empty lines at the end of the file."),
                   CURRENT_FUNCTION);
  }
}

void CFEASolver::SetReferenceGeometry(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  const auto iZone = config->GetiZone();
  const auto fileFormat = config->GetRefGeomFileFormat();

  /*--- Restart the solution from file information ---*/

  auto filename = config->GetRefGeomFEMFileName();

  /*--- If multizone, append zone name ---*/

  filename = config->GetMultizoneFileName(filename, iZone, ".csv");

  ifstream referenceFile;
  referenceFile.open(filename);

  /*--- In case there is no file ---*/

  if (referenceFile.fail()) {
    SU2_MPI::Error("There is no FEM reference geometry file!!", CURRENT_FUNCTION);
  }

  if (rank == MASTER_NODE) cout << "Filename: " << filename << " and format " << fileFormat << "." << endl;

  /*--- Read all lines in the restart file ---*/

  unsigned long iPointGlobalLocal = 0, iPointGlobal = 0;
  string textLine;

  /*--- The first line is the header ---*/

  getline(referenceFile, textLine);

  while (getline(referenceFile, textLine)) {
    vector<string> pointLine = PrintingToolbox::Split(textLine, ',');

    /*--- Retrieve local index. If this node from the restart file lives
       on a different processor, the value of iPointLocal will be -1.
       Otherwise, the local index for this node on the current processor
       will be returned and used to instantiate the vars. ---*/

    auto iPointLocal = geometry->GetGlobalToLocalPoint(iPointGlobal);

    if (iPointLocal >= 0) {
      su2double sol[MAXNVAR] = {0.0};

      if (nDim == 2) {
        sol[0] = PrintingToolbox::stod(pointLine[3]);
        sol[1] = PrintingToolbox::stod(pointLine[4]);
      } else {
        sol[0] = PrintingToolbox::stod(pointLine[4]);
        sol[1] = PrintingToolbox::stod(pointLine[5]);
        sol[2] = PrintingToolbox::stod(pointLine[6]);
      }

      for (unsigned short iVar = 0; iVar < nVar; iVar++) nodes->SetReferenceGeometry(iPointLocal, iVar, sol[iVar]);

      iPointGlobalLocal++;
    }
    iPointGlobal++;
  }

  /*--- Detect a wrong solution file ---*/

  if (iPointGlobalLocal != nPointDomain) {
    SU2_MPI::Error(string("The solution file ") + filename + string(" doesn't match with the mesh file!\n") +
                       string("It could be empty lines at the end of the file."),
                   CURRENT_FUNCTION);
  }
}

void CFEASolver::SetVertexEliminationSchedule(CGeometry* geometry, const vector<unsigned short>& markers) {
  SU2_ZONE_SCOPED

  /*--- Store global point indices of essential BC markers. ---*/
  vector<unsigned long> myPoints;

  for (auto iMarker : markers) {
    for (auto iVertex = 0ul; iVertex < geometry->nVertex[iMarker]; iVertex++) {
      auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();
      myPoints.push_back(geometry->nodes->GetGlobalIndex(iPoint));
    }
  }

  CommunicateExtraEliminationVertices(geometry, myPoints);
}

void CFEASolver::Preprocessing(CGeometry* geometry, CSolver** solverContainer, CConfig* config, unsigned short iMesh,
                               unsigned short iRKStep, unsigned short runTimeEqSystem, bool output) {
  SU2_ZONE_SCOPED

  const bool dynamic = config->GetTimeDomain();
  const bool discAdjFem = (config->GetKindSolver() == MainSolver::DISC_ADJ_FEM);
  const bool topologyMode = config->GetTopologyOptimization();

  /*--- Set the pointer to the heat solver so we can access temperatures. ---*/
  if (config->GetWeaklyCoupledHeat()) {
    heatNodes = solverContainer[HEAT_SOL]->GetNodes();
  }

  /*
   * For topology optimization we apply a filter on the design density field to avoid
   * numerical issues (checkerboards), ensure mesh independence, and impose a length scale.
   * This has to be done before computing the mass matrix and the dead load terms.
   * This filter, and the volume fraction objective function, require the element volumes,
   * so we ask "geometry" to compute them.
   * This only needs to be done for the undeformed (initial) shape.
   */
  if (topologyMode && !topolFilterApplied) {
    geometry->SetElemVolume();
    FilterElementDensities(geometry, config);
    topolFilterApplied = true;
  }

  /*
   * If the problem is dynamic we need a mass matrix, which will be constant along the calculation
   * both for linear and nonlinear analysis, i.e. only computed once on the first time step.
   *
   * The same with the integration constants, as for now we consider the time step to be constant.
   */
  if (dynamic && (initialCalc || discAdjFem)) {
    ComputeIntegrationConstants(config);
    ComputeMassMatrix(geometry, config);
  }

  /*
   * If body forces are taken into account, we need to compute the term that goes into the residual,
   * which will be constant along the calculation both for linear and nonlinear analysis.
   *
   * Only initialized once, at the first iteration of the first time step.
   */
  if (bodyForces && (initialCalc || discAdjFem)) ComputeBodyForces(geometry, config);

  /*--- Clear the linear system solution. ---*/
  SU2_OMP_PARALLEL { linSysSol.SetValZero(); }
  END_SU2_OMP_PARALLEL

  /*--- Clear external forces. ---*/
  nodes->ClearSurfaceLoadRes();

  /*--- Next call to Preprocessing will not be "initial_calc" and linear operations will not be repeated. ---*/
  initialCalc = false;
}

void CFEASolver::SetInitialCondition(CGeometry** geometry, CSolver*** solverContainer, CConfig* config,
                                     unsigned long timeIter) {
  SU2_ZONE_SCOPED

  SU2_OMP_PARALLEL {
    su2double zeros[MAXNVAR] = {0.0};
    if (!config->GetPrestretch()) {
      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) nodes->SetSolution(iPoint, zeros);
      END_SU2_OMP_FOR
    } else {
      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) nodes->SetSolution(iPoint, nodes->GetPrestretch(iPoint));
      END_SU2_OMP_FOR
    }
    if (config->GetTimeDomain()) {
      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) {
        nodes->SetSolutionVel(iPoint, zeros);
        nodes->SetSolutionAccel(iPoint, zeros);
      }
      END_SU2_OMP_FOR
    }
  }
  END_SU2_OMP_PARALLEL
}

void CFEASolver::ComputeStiffMatrix(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  const bool topologyMode = config->GetTopologyOptimization();
  const su2double simpExponent = config->GetSIMPExponent();
  const su2double simpMinstiff = config->GetSIMPMinStiffness();
  const su2double tRef = config->GetTemperatureRef();

  /*--- Start OpenMP parallel region. ---*/

  SU2_OMP_PARALLEL {
    /*--- Clear vector and matrix before calculation. ---*/
    linSysRes.SetValZero();
    jacobian.SetValZero();

    for (auto color : elemColoring) {
      /*--- Chunk size is at least OMP_MIN_SIZE and a multiple of the color group size. ---*/
      SU2_OMP_FOR_DYN(NextMultiple(OMP_MIN_SIZE, color.groupSize))
      for (auto k = 0ul; k < color.size; ++k) {
        auto iElem = color.indices[k];

        unsigned short iNode, jNode, iDim, iVar;

        int thread = omp_get_thread_num();

        /*--- Convert VTK type to index in the element container. ---*/
        int elKind;
        unsigned short nNodes;
        GetElemKindAndNumNodes(geometry->elem[iElem]->GetVTKType(), elKind, nNodes);

        /*--- Each thread needs a dedicated element. ---*/
        CElement* element = elementContainer[FEA_TERM][elKind + thread * MAX_FE_KINDS];

        /*--- For the number of nodes, get the coordinates and cache the point indices. ---*/
        unsigned long indexNode[MAXNNODE_3D];

        for (iNode = 0; iNode < nNodes; iNode++) {
          indexNode[iNode] = geometry->elem[iElem]->GetNode(iNode);

          for (iDim = 0; iDim < nDim; iDim++) {
            su2double valCoord = GetValCoord(geometry, indexNode[iNode], iDim);
            su2double valSol = nodes->GetSolution(indexNode[iNode], iDim) + valCoord;
            element->SetRefCoord(iNode, iDim, valCoord);
            element->SetCurrCoord(iNode, iDim, valSol);
          }
          if (heatNodes) {
            element->SetTemperature(iNode, heatNodes->GetSolution(indexNode[iNode], 0) * tRef);
          }
        }

        /*--- In topology mode determine the penalty to apply to the stiffness. ---*/
        su2double simpPenalty = 1.0;
        if (topologyMode) {
          su2double density = elementProperties[iElem]->GetPhysicalDensity();
          simpPenalty = simpMinstiff + (1.0 - simpMinstiff) * pow(density, simpExponent);
        }

        /*--- Set the properties of the element ---*/
        element->SetElProperties(elementProperties[iElem]);

        /*--- Compute the components of the jacobian and the stress term, one numerics per thread. ---*/
        const auto numTerm = elementProperties[iElem]->GetMatMod();

        numericsContainer.Get(numTerm, thread)->ComputeTangentMatrix(element, config);

        /*--- Update residual and stiffness matrix with contributions from the element. ---*/
        for (iNode = 0; iNode < nNodes; iNode++) {
          if (lockStrategy) omp_set_lock(&updateLocks[indexNode[iNode]]);

          auto ta = element->GetKtA(iNode);
          for (iVar = 0; iVar < nVar; iVar++) linSysRes(indexNode[iNode], iVar) -= simpPenalty * ta[iVar];

          for (jNode = 0; jNode < nNodes; jNode++) {
            auto kab = element->GetKab(iNode, jNode);
            jacobian.AddBlock(indexNode[iNode], indexNode[jNode], kab, simpPenalty);
          }

          if (lockStrategy) omp_unset_lock(&updateLocks[indexNode[iNode]]);
        }

      }  // end iElem loop
      END_SU2_OMP_FOR

    }  // end color loop
  }
  END_SU2_OMP_PARALLEL
}

void CFEASolver::ComputeStiffMatrixNodalStressRes(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  const bool prestretchFem = config->GetPrestretch();
  const bool deEffects = config->GetDEEffects();

  const bool topologyMode = config->GetTopologyOptimization();
  const su2double simpExponent = config->GetSIMPExponent();
  const su2double simpMinstiff = config->GetSIMPMinStiffness();
  const su2double tRef = config->GetTemperatureRef();

  /*--- Start OpenMP parallel region. ---*/

  SU2_OMP_PARALLEL {
    /*--- Clear vector and matrix before calculation. ---*/
    linSysRes.SetValZero();
    jacobian.SetValZero();

    for (auto color : elemColoring) {
      /*--- Chunk size is at least OMP_MIN_SIZE and a multiple of the color group size. ---*/
      SU2_OMP_FOR_DYN(NextMultiple(OMP_MIN_SIZE, color.groupSize))
      for (auto k = 0ul; k < color.size; ++k) {
        auto iElem = color.indices[k];

        unsigned short iNode, jNode, iDim, iVar;

        int thread = omp_get_thread_num();

        /*--- Convert VTK type to index in the element container. ---*/
        int elKind;
        unsigned short nNodes;
        GetElemKindAndNumNodes(geometry->elem[iElem]->GetVTKType(), elKind, nNodes);

        /*--- Each thread needs a dedicated element. ---*/
        CElement* feaElem = elementContainer[FEA_TERM][elKind + thread * MAX_FE_KINDS];
        CElement* deElem = elementContainer[DE_TERM][elKind + thread * MAX_FE_KINDS];

        /*--- For the number of nodes, we get the coordinates from the connectivity matrix ---*/
        unsigned long indexNode[MAXNNODE_3D];

        for (iNode = 0; iNode < nNodes; iNode++) {
          indexNode[iNode] = geometry->elem[iElem]->GetNode(iNode);

          for (iDim = 0; iDim < nDim; iDim++) {
            /*--- Compute current coordinate. ---*/
            su2double valCoord = GetValCoord(geometry, indexNode[iNode], iDim);
            su2double valSol = nodes->GetSolution(indexNode[iNode], iDim) + valCoord;

            /*--- If pre-stretched the reference coordinate is stored in the nodes. ---*/
            if (prestretchFem) valCoord = nodes->GetPrestretch(indexNode[iNode], iDim);

            /*--- Set coordinates. ---*/
            feaElem->SetCurrCoord(iNode, iDim, valSol);
            feaElem->SetRefCoord(iNode, iDim, valCoord);

            if (deEffects) {
              deElem->SetCurrCoord(iNode, iDim, valSol);
              deElem->SetRefCoord(iNode, iDim, valCoord);
            }
          }
          if (heatNodes) {
            feaElem->SetTemperature(iNode, heatNodes->GetSolution(indexNode[iNode], 0) * tRef);
          }
        }

        /*--- In topology mode determine the penalty to apply to the stiffness. ---*/
        su2double simpPenalty = 1.0;
        if (topologyMode) {
          su2double density = elementProperties[iElem]->GetPhysicalDensity();
          simpPenalty = simpMinstiff + (1.0 - simpMinstiff) * pow(density, simpExponent);
        }

        /*--- Set the properties of the element. ---*/
        feaElem->SetElProperties(elementProperties[iElem]);
        if (deEffects) deElem->SetElProperties(elementProperties[iElem]);

        /*--- Compute the components of the Jacobian and the stress term for the material. ---*/
        const auto numTerm = elementProperties[iElem]->GetMatMod();

        numericsContainer.Get(numTerm, thread)->ComputeTangentMatrix(feaElem, config);

        /*--- Compute the electric component of the Jacobian and the stress term. ---*/
        if (deEffects) numericsContainer.Get(DE_TERM, thread)->ComputeTangentMatrix(deElem, config);

        /*--- Update residual and stiffness matrix with contributions from the element. ---*/
        for (iNode = 0; iNode < nNodes; iNode++) {
          if (lockStrategy) omp_set_lock(&updateLocks[indexNode[iNode]]);

          auto ta = feaElem->GetKtA(iNode);
          for (iVar = 0; iVar < nVar; iVar++) linSysRes(indexNode[iNode], iVar) -= simpPenalty * ta[iVar];

          /*--- Retrieve the electric contribution to the residual. ---*/
          if (deEffects) {
            auto taDE = deElem->GetKtA(iNode);
            for (iVar = 0; iVar < nVar; iVar++) linSysRes(indexNode[iNode], iVar) -= simpPenalty * taDE[iVar];
          }

          for (jNode = 0; jNode < nNodes; jNode++) {
            /*--- Get a pointer to the matrix block to perform the update. ---*/
            auto kij = jacobian.GetBlock(indexNode[iNode], indexNode[jNode]);

            /*--- Retrieve the values of the FEA term. ---*/
            auto kab = feaElem->GetKab(iNode, jNode);
            su2double ksAb = feaElem->GetKsAb(iNode, jNode);

            /*--- Full block. ---*/
            for (iVar = 0; iVar < nVar * nVar; iVar++) kij[iVar] += SU2_TYPE::GetValue(simpPenalty * kab[iVar]);

            /*--- Only the block's diagonal. ---*/
            for (iVar = 0; iVar < nVar; iVar++) kij[iVar * (nVar + 1)] += SU2_TYPE::GetValue(simpPenalty * ksAb);

            /*--- Retrieve the electric contribution to the Jacobian ---*/
            if (deEffects) {
              // auto Kab_DE = de_elem->Get_Kab(iNode, jNode);
              su2double ksAbDE = deElem->GetKsAb(iNode, jNode);

              for (iVar = 0; iVar < nVar; iVar++) kij[iVar * (nVar + 1)] += SU2_TYPE::GetValue(simpPenalty * ksAbDE);
            }
          }

          if (lockStrategy) omp_unset_lock(&updateLocks[indexNode[iNode]]);
        }

      }  // end iElem loop
      END_SU2_OMP_FOR

    }  // end color loop
  }
  END_SU2_OMP_PARALLEL
}

void CFEASolver::ComputeMassMatrix(const CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  const bool topologyMode = config->GetTopologyOptimization();
  const su2double simpMinstiff = config->GetSIMPMinStiffness();
  const su2double tRef = config->GetTemperatureRef();

  /*--- Never record this method as the mass matrix is passive (but the mass residual is not). ---*/
  const bool wasActive = AD::BeginPassive();

  /*--- Start OpenMP parallel region. ---*/

  SU2_OMP_PARALLEL {
    /*--- Clear matrix before calculation. ---*/
    massMatrix.SetValZero();

    for (auto color : elemColoring) {
      /*--- Chunk size is at least OMP_MIN_SIZE and a multiple of the color group size. ---*/
      SU2_OMP_FOR_DYN(NextMultiple(OMP_MIN_SIZE, color.groupSize))
      for (auto k = 0ul; k < color.size; ++k) {
        auto iElem = color.indices[k];

        unsigned short iNode, jNode, iDim, iVar;

        int thread = omp_get_thread_num();

        /*--- Convert VTK type to index in the element container. ---*/
        int elKind;
        unsigned short nNodes;
        GetElemKindAndNumNodes(geometry->elem[iElem]->GetVTKType(), elKind, nNodes);

        /*--- Each thread needs a dedicated element. ---*/
        CElement* element = elementContainer[FEA_TERM][elKind + thread * MAX_FE_KINDS];

        /*--- For the number of nodes, get the coordinates and cache the point indices. ---*/
        unsigned long indexNode[MAXNNODE_3D];

        for (iNode = 0; iNode < nNodes; iNode++) {
          indexNode[iNode] = geometry->elem[iElem]->GetNode(iNode);
          for (iDim = 0; iDim < nDim; iDim++) {
            su2double valCoord = GetValCoord(geometry, indexNode[iNode], iDim);
            element->SetRefCoord(iNode, iDim, valCoord);
          }
          if (heatNodes) {
            element->SetTemperature(iNode, heatNodes->GetSolution(indexNode[iNode], 0) * tRef);
          }
        }

        /*--- In topology mode determine the penalty to apply to the mass,
         *    linear function of the physical density. ---*/
        su2double simpPenalty = 1.0;
        if (topologyMode) {
          simpPenalty = simpMinstiff + (1.0 - simpMinstiff) * elementProperties[iElem]->GetPhysicalDensity();
        }

        /*--- Set the properties of the element and compute its mass matrix. ---*/
        element->SetElProperties(elementProperties[iElem]);

        numericsContainer.Get(FEA_TERM, thread)->ComputeMassMatrix(element, config);

        /*--- Add contributions of this element to the mass matrix. ---*/
        for (iNode = 0; iNode < nNodes; iNode++) {
          if (lockStrategy) omp_set_lock(&updateLocks[indexNode[iNode]]);

          for (jNode = 0; jNode < nNodes; jNode++) {
            auto mij = massMatrix.GetBlock(indexNode[iNode], indexNode[jNode]);
            su2double mab = simpPenalty * element->GetMab(iNode, jNode);

            for (iVar = 0; iVar < nVar; iVar++) mij[iVar * (nVar + 1)] += SU2_TYPE::GetValue(mab);
          }

          if (lockStrategy) omp_unset_lock(&updateLocks[indexNode[iNode]]);
        }

      }  // end iElem loop
      END_SU2_OMP_FOR

    }  // end color loop
  }
  END_SU2_OMP_PARALLEL

  AD::EndPassive(wasActive);
}

void CFEASolver::ComputeMassRes(const CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  const bool topologyMode = config->GetTopologyOptimization();
  const su2double simpMinstiff = config->GetSIMPMinStiffness();
  const su2double tRef = config->GetTemperatureRef();

  /*--- Clear vector before calculation. ---*/
  timeRes.SetValZero();
  SU2_OMP_BARRIER

  for (auto color : elemColoring) {
    /*--- Chunk size is at least OMP_MIN_SIZE and a multiple of the color group size. ---*/
    SU2_OMP_FOR_DYN(NextMultiple(OMP_MIN_SIZE, color.groupSize))
    for (auto k = 0ul; k < color.size; ++k) {
      auto iElem = color.indices[k];

      unsigned short iNode, jNode, iDim, iVar;

      int thread = omp_get_thread_num();

      /*--- Convert VTK type to index in the element container. ---*/
      int elKind;
      unsigned short nNodes;
      GetElemKindAndNumNodes(geometry->elem[iElem]->GetVTKType(), elKind, nNodes);

      /*--- Each thread needs a dedicated element. ---*/
      CElement* element = elementContainer[FEA_TERM][elKind + thread * MAX_FE_KINDS];

      /*--- For the number of nodes, get the coordinates and cache the point indices. ---*/
      unsigned long indexNode[MAXNNODE_3D];

      for (iNode = 0; iNode < nNodes; iNode++) {
        indexNode[iNode] = geometry->elem[iElem]->GetNode(iNode);
        for (iDim = 0; iDim < nDim; iDim++) {
          su2double valCoord = GetValCoord(geometry, indexNode[iNode], iDim);
          element->SetRefCoord(iNode, iDim, valCoord);
        }
        if (heatNodes) {
          element->SetTemperature(iNode, heatNodes->GetSolution(indexNode[iNode], 0) * tRef);
        }
      }

      /*--- In topology mode determine the penalty to apply to the mass,
       *    linear function of the physical density. ---*/
      su2double simpPenalty = 1.0;
      if (topologyMode) {
        simpPenalty = simpMinstiff + (1.0 - simpMinstiff) * elementProperties[iElem]->GetPhysicalDensity();
      }

      /*--- Set the properties of the element and compute its mass matrix. ---*/
      element->SetElProperties(elementProperties[iElem]);

      numericsContainer.Get(FEA_TERM, thread)->ComputeMassMatrix(element, config);

      /*--- Add contributions of this element to the mass residual.
       *    Equiv. to a matrix vector product with the mass matrix. ---*/
      for (iNode = 0; iNode < nNodes; iNode++) {
        if (lockStrategy) omp_set_lock(&updateLocks[indexNode[iNode]]);

        for (jNode = 0; jNode < nNodes; jNode++) {
          su2double mab = simpPenalty * element->GetMab(iNode, jNode);

          for (iVar = 0; iVar < nVar; iVar++)
            timeRes(indexNode[iNode], iVar) += mab * timeResAux(indexNode[jNode], iVar);
        }

        if (lockStrategy) omp_unset_lock(&updateLocks[indexNode[iNode]]);
      }

    }  // end iElem loop
    END_SU2_OMP_FOR

  }  // end color loop
}

void CFEASolver::ComputeNodalStressRes(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  const bool prestretchFem = config->GetPrestretch();

  const bool topologyMode = config->GetTopologyOptimization();
  const su2double simpExponent = config->GetSIMPExponent();
  const su2double simpMinstiff = config->GetSIMPMinStiffness();
  const su2double tRef = config->GetTemperatureRef();

  /*--- Start OpenMP parallel region. ---*/

  SU2_OMP_PARALLEL {
    /*--- Clear vector before calculation. ---*/
    linSysRes.SetValZero();
    SU2_OMP_BARRIER

    for (auto color : elemColoring) {
      /*--- Chunk size is at least OMP_MIN_SIZE and a multiple of the color group size. ---*/
      SU2_OMP_FOR_DYN(NextMultiple(OMP_MIN_SIZE, color.groupSize))
      for (auto k = 0ul; k < color.size; ++k) {
        auto iElem = color.indices[k];

        unsigned short iNode, iDim, iVar;

        int thread = omp_get_thread_num();

        /*--- Convert VTK type to index in the element container. ---*/
        int elKind;
        unsigned short nNodes;
        GetElemKindAndNumNodes(geometry->elem[iElem]->GetVTKType(), elKind, nNodes);

        /*--- Each thread needs a dedicated element. ---*/
        CElement* element = elementContainer[FEA_TERM][elKind + thread * MAX_FE_KINDS];

        /*--- For the number of nodes, we get the coordinates from the connectivity matrix ---*/
        unsigned long indexNode[MAXNNODE_3D];

        for (iNode = 0; iNode < nNodes; iNode++) {
          indexNode[iNode] = geometry->elem[iElem]->GetNode(iNode);

          for (iDim = 0; iDim < nDim; iDim++) {
            /*--- Compute current coordinate. ---*/
            su2double valCoord = GetValCoord(geometry, indexNode[iNode], iDim);
            su2double valSol = nodes->GetSolution(indexNode[iNode], iDim) + valCoord;

            /*--- If pre-stretched the reference coordinate is stored in the nodes. ---*/
            if (prestretchFem) valCoord = nodes->GetPrestretch(indexNode[iNode], iDim);

            /*--- Set coordinates. ---*/
            element->SetCurrCoord(iNode, iDim, valSol);
            element->SetRefCoord(iNode, iDim, valCoord);
          }
          if (heatNodes) {
            element->SetTemperature(iNode, heatNodes->GetSolution(indexNode[iNode], 0) * tRef);
          }
        }

        /*--- In topology mode determine the penalty to apply to the stiffness ---*/
        su2double simpPenalty = 1.0;
        if (topologyMode) {
          su2double density = elementProperties[iElem]->GetPhysicalDensity();
          simpPenalty = simpMinstiff + (1.0 - simpMinstiff) * pow(density, simpExponent);
        }

        /*--- Set the properties of the element. ---*/
        element->SetElProperties(elementProperties[iElem]);

        /*--- Compute the components of the Jacobian and the stress term for the material. ---*/
        const auto numTerm = elementProperties[iElem]->GetMatMod();

        numericsContainer.Get(numTerm, thread)->ComputeNodalStressTerm(element, config);

        for (iNode = 0; iNode < nNodes; iNode++) {
          if (lockStrategy) omp_set_lock(&updateLocks[indexNode[iNode]]);

          auto ta = element->GetKtA(iNode);
          for (iVar = 0; iVar < nVar; iVar++) linSysRes(indexNode[iNode], iVar) -= simpPenalty * ta[iVar];

          if (lockStrategy) omp_unset_lock(&updateLocks[indexNode[iNode]]);
        }

      }  // end iElem loop
      END_SU2_OMP_FOR

    }  // end color loop
  }
  END_SU2_OMP_PARALLEL
}

void CFEASolver::ComputeNodalStress(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  const bool prestretchFem = config->GetPrestretch();

  const bool topologyMode = config->GetTopologyOptimization();
  const su2double simpExponent = config->GetSIMPExponent();
  const su2double simpMinstiff = config->GetSIMPMinStiffness();
  const su2double tRef = config->GetTemperatureRef();

  const auto stressParam = config->GetStressPenaltyParam();
  const su2double stressScale = 1.0 / stressParam[0];
  const su2double ksMult = stressParam[1];

  const unsigned short nStress = 2 * nDim;

  su2double stressPenalty = 0.0;
  su2double maxVonMisesStress = 0.0;

  /*--- Start OpenMP parallel region. ---*/

  SU2_OMP_PARALLEL {
    /*--- Some parts are not recorded, atm only stressPenalty is differentiated to save memory. ---*/
    bool wasActive = AD::BeginPassive();

    /*--- Clear reactions. ---*/
    linSysReact.SetValZero();

    /*--- Restart stress to avoid adding over results from previous time steps. ---*/
    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
      for (unsigned short iStress = 0; iStress < nStress; iStress++) {
        nodes->SetStressFEM(iPoint, iStress, 0.0);
      }
    }
    END_SU2_OMP_FOR
    AD::EndPassive(wasActive);

    for (auto color : elemColoring) {
      su2double stressPen = 0.0;

      /*--- Chunk size is at least OMP_MIN_SIZE and a multiple of the color group size. ---*/
      SU2_OMP_FOR_DYN(NextMultiple(OMP_MIN_SIZE, color.groupSize))
      for (auto k = 0ul; k < color.size; ++k) {
        auto iElem = color.indices[k];

        unsigned short iNode, iDim, iVar, iStress;

        int thread = omp_get_thread_num();

        /*--- Convert VTK type to index in the element container. ---*/
        int elKind;
        unsigned short nNodes;
        GetElemKindAndNumNodes(geometry->elem[iElem]->GetVTKType(), elKind, nNodes);

        /*--- Each thread needs a dedicated element. ---*/
        CElement* element = elementContainer[FEA_TERM][elKind + thread * MAX_FE_KINDS];

        /*--- For the number of nodes, we get the coordinates from the connectivity matrix ---*/
        unsigned long indexNode[MAXNNODE_3D];

        for (iNode = 0; iNode < nNodes; iNode++) {
          indexNode[iNode] = geometry->elem[iElem]->GetNode(iNode);

          for (iDim = 0; iDim < nDim; iDim++) {
            /*--- Compute current coordinate. ---*/
            su2double valCoord = geometry->nodes->GetCoord(indexNode[iNode], iDim);
            su2double valSol = nodes->GetSolution(indexNode[iNode], iDim) + valCoord;

            /*--- If pre-stretched the reference coordinate is stored in the nodes. ---*/
            if (prestretchFem) valCoord = nodes->GetPrestretch(indexNode[iNode], iDim);

            /*--- Set coordinates. ---*/
            element->SetCurrCoord(iNode, iDim, valSol);
            element->SetRefCoord(iNode, iDim, valCoord);
          }
          if (heatNodes) {
            element->SetTemperature(iNode, heatNodes->GetSolution(indexNode[iNode], 0) * tRef);
          }
        }

        /*--- In topology mode determine the penalty to apply to the stiffness ---*/
        su2double simpPenalty = 1.0;
        if (topologyMode) {
          su2double density = elementProperties[iElem]->GetPhysicalDensity();
          simpPenalty = simpMinstiff + (1.0 - simpMinstiff) * pow(density, simpExponent);
        }

        /*--- Set the properties of the element. ---*/
        element->SetElProperties(elementProperties[iElem]);

        /*--- Compute the averaged nodal stresses. ---*/
        const auto numTerm = elementProperties[iElem]->GetMatMod();

        auto elStress = numericsContainer.Get(numTerm, thread)->ComputeAveragedNodalStress(element, config);

        stressPen += exp(ksMult * elStress * simpPenalty * stressScale);

        wasActive = AD::BeginPassive();

        for (iNode = 0; iNode < nNodes; iNode++) {
          auto iPoint = indexNode[iNode];

          if (lockStrategy) omp_set_lock(&updateLocks[iPoint]);

          auto ta = element->GetKtA(iNode);
          for (iVar = 0; iVar < nVar; iVar++) linSysReact(iPoint, iVar) += simpPenalty * ta[iVar];

          /*--- Divide the nodal stress by the number of elements that will contribute to this point. ---*/
          su2double weight = simpPenalty / geometry->nodes->GetnElem(iPoint);

          for (iStress = 0; iStress < nStress; iStress++)
            nodes->AddStressFEM(iPoint, iStress, weight * element->GetNodalStress(iNode, iStress));

          if (lockStrategy) omp_unset_lock(&updateLocks[iPoint]);
        }

        AD::EndPassive(wasActive);

      }  // end iElem loop
      END_SU2_OMP_FOR
      AtomicAdd(stressPen, stressPenalty);

    }  // end color loop

    wasActive = AD::BeginPassive();

    /*--- Compute the von Misses stress at each point, and the maximum for the domain. ---*/
    su2double maxVonMises = 0.0;

    SU2_OMP_FOR_(schedule(static, omp_chunk_size) SU2_NOWAIT)
    for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
      const auto vms = CFEAElasticity::VonMisesStress(nDim, nodes->GetStressFEM(iPoint));

      nodes->SetVonMisesStress(iPoint, vms);

      maxVonMises = max(maxVonMises, vms);
    }
    END_SU2_OMP_FOR
    AtomicMax(maxVonMises, maxVonMisesStress);

    AD::EndPassive(wasActive);
  }
  END_SU2_OMP_PARALLEL

  /*--- Set the value of the maxVonMisesStress as the CFEA coeffient ---*/
  SU2_MPI::Allreduce(&maxVonMisesStress, &totalCFEA, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());

  /*--- Reduce the stress penalty over all ranks ---*/
  SU2_MPI::Allreduce(&stressPenalty, &totalOFStressPenalty, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  totalOFStressPenalty = log(totalOFStressPenalty) / ksMult - 1.0;

  bool outputReactions = false;

  if (outputReactions) {
    const bool dynamic = config->GetTimeDomain();

    ofstream myfile;
    myfile.open("Reactions.txt");

    unsigned short iMarker, iDim, iVar;
    unsigned long iPoint, iVertex;
    su2double valReaction, valCoord;

    if (!dynamic) {
      /*--- Loop over all the markers  ---*/
      for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) switch (config->GetMarkerAllKindBC(iMarker)) {
            /*--- If it corresponds to a clamped boundary  ---*/

          case CLAMPED_BOUNDARY:

            myfile << "MARKER " << iMarker << ":" << endl;

            /*--- Loop over all the vertices  ---*/
            for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
              /*--- Get node index ---*/
              iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

              myfile << "Node " << iPoint << "."
                     << " \t ";

              for (iDim = 0; iDim < nDim; iDim++) {
                /*--- Retrieve coordinate ---*/
                valCoord = geometry->nodes->GetCoord(iPoint, iDim);
                myfile << "X" << iDim + 1 << ": " << valCoord << " \t ";
              }

              for (iVar = 0; iVar < nVar; iVar++) {
                /*--- Retrieve reaction ---*/
                valReaction = linSysReact(iPoint, iVar);
                myfile << "F" << iVar + 1 << ": " << valReaction << " \t ";
              }

              myfile << endl;
            }
            myfile << endl;
            break;
        }
    } else if (dynamic) {
      switch (config->GetKindTimeIntSchemeFEA()) {
        case (StructTimeInt::NEWMARK_IMPLICIT):

          /*--- Loop over all points, and set aux vector TimeRes_Aux = a0*U+a2*U'+a3*U'' ---*/
          for (iPoint = 0; iPoint < geometry->GetnPoint(); iPoint++) {
            for (iVar = 0; iVar < nVar; iVar++) {
              timeResAux(iPoint, iVar) = aDt[0] * nodes->GetSolutionTimeN(iPoint, iVar) -      // a0*U(t)
                                         aDt[0] * nodes->GetSolution(iPoint, iVar) +           // a0*U(t+dt)(k-1)
                                         aDt[2] * nodes->GetSolutionVelTimeN(iPoint, iVar) +   // a2*U'(t)
                                         aDt[3] * nodes->GetSolutionAccelTimeN(iPoint, iVar);  // a3*U''(t)
            }
          }

          /*--- Once computed, compute M*TimeRes_Aux ---*/
          ComputeMassRes(geometry, config);

          /*--- Loop over all the markers  ---*/
          for (iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) switch (config->GetMarkerAllKindBC(iMarker)) {
                /*--- If it corresponds to a clamped boundary  ---*/

              case CLAMPED_BOUNDARY:

                myfile << "MARKER " << iMarker << ":" << endl;

                /*--- Loop over all the vertices  ---*/
                for (iVertex = 0; iVertex < geometry->nVertex[iMarker]; iVertex++) {
                  /*--- Get node index ---*/
                  iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

                  myfile << "Node " << iPoint << "."
                         << " \t ";

                  for (iDim = 0; iDim < nDim; iDim++) {
                    /*--- Retrieve coordinate ---*/
                    valCoord = geometry->nodes->GetCoord(iPoint, iDim);
                    myfile << "X" << iDim + 1 << ": " << valCoord << " \t ";
                  }

                  for (iVar = 0; iVar < nVar; iVar++) {
                    /*--- Retrieve the time contribution and reaction. ---*/
                    valReaction = linSysReact(iPoint, iVar) + timeRes(iPoint, iVar);
                    myfile << "F" << iVar + 1 << ": " << valReaction << " \t ";
                  }

                  myfile << endl;
                }
                myfile << endl;
                break;
            }

          break;
        case (StructTimeInt::GENERALIZED_ALPHA):
          cout << "NOT IMPLEMENTED YET" << endl;
          break;
      }
    }

    myfile.close();
  }
}

void CFEASolver::ComputeBodyForces(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  const su2double tRef = config->GetTemperatureRef();

  /*--- Start OpenMP parallel region. ---*/

  SU2_OMP_PARALLEL {
    /*--- Clear integrated body forces before calculation. ---*/
    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) nodes->ClearBodyForcesRes(iPoint);
    END_SU2_OMP_FOR

    for (auto color : elemColoring) {
      /*--- Chunk size is at least OMP_MIN_SIZE and a multiple of the color group size. ---*/
      SU2_OMP_FOR_DYN(NextMultiple(OMP_MIN_SIZE, color.groupSize))
      for (auto k = 0ul; k < color.size; ++k) {
        auto iElem = color.indices[k];

        unsigned short iNode, iDim, iVar;

        int thread = omp_get_thread_num();

        /*--- Convert VTK type to index in the element container. ---*/
        int elKind;
        unsigned short nNodes;
        GetElemKindAndNumNodes(geometry->elem[iElem]->GetVTKType(), elKind, nNodes);

        /*--- Each thread needs a dedicated element. ---*/
        CElement* element = elementContainer[FEA_TERM][elKind + thread * MAX_FE_KINDS];

        /*--- For the number of nodes, get the coordinates and cache the point indices. ---*/
        unsigned long indexNode[MAXNNODE_3D];

        for (iNode = 0; iNode < nNodes; iNode++) {
          indexNode[iNode] = geometry->elem[iElem]->GetNode(iNode);
          for (iDim = 0; iDim < nDim; iDim++) {
            su2double valCoord = GetValCoord(geometry, indexNode[iNode], iDim);
            element->SetRefCoord(iNode, iDim, valCoord);
          }
          if (heatNodes) {
            element->SetTemperature(iNode, heatNodes->GetSolution(indexNode[iNode], 0) * tRef);
          }
        }

        /*--- Penalize the dead load, do it by default to avoid unecessary "ifs", since it
         *    goes to the RHS there is no need to have a minimum value for stability ---*/
        su2double simpPenalty = elementProperties[iElem]->GetPhysicalDensity();

        /*--- Set the properties of the element and compute its mass matrix. ---*/
        element->SetElProperties(elementProperties[iElem]);

        numericsContainer.Get(FEA_TERM, thread)->ComputeBodyForces(element, config);

        /*--- Add contributions of this element to the mass matrix. ---*/
        for (iNode = 0; iNode < nNodes; iNode++) {
          if (lockStrategy) omp_set_lock(&updateLocks[indexNode[iNode]]);

          auto deadLoad = element->GetFDLA(iNode);

          su2double auxDeadLoad[MAXNVAR];
          for (iVar = 0; iVar < nVar; iVar++) auxDeadLoad[iVar] = simpPenalty * deadLoad[iVar];

          nodes->AddBodyForcesRes(indexNode[iNode], auxDeadLoad);

          if (lockStrategy) omp_unset_lock(&updateLocks[indexNode[iNode]]);
        }
      }
      END_SU2_OMP_FOR

    }  // end color loop
  }
  END_SU2_OMP_PARALLEL
}

void CFEASolver::ComputeIntegrationConstants(const CConfig* config) {
  SU2_ZONE_SCOPED

  su2double deltaT = config->GetDeltaUnstTime();

  su2double gamma = config->GetNewmarkGamma(), beta = config->GetNewmarkBeta();

  switch (config->GetKindTimeIntSchemeFEA()) {
    case (StructTimeInt::NEWMARK_IMPLICIT):

      /*--- Integration constants for Newmark scheme ---*/

      aDt[0] = 1 / (beta * pow(deltaT, 2.0));
      aDt[1] = gamma / (beta * deltaT);
      aDt[2] = 1 / (beta * deltaT);
      aDt[3] = 1 / (2 * beta) - 1;
      aDt[4] = gamma / beta - 1;
      aDt[5] = (deltaT / 2) * (gamma / beta - 2);
      aDt[6] = deltaT * (1 - gamma);
      aDt[7] = gamma * deltaT;
      aDt[8] = 0.0;

      break;

    case (StructTimeInt::GENERALIZED_ALPHA):

      /*--- Integration constants for Generalized Alpha ---*/
      /*--- Needs to be updated if accounting for structural damping ---*/

      //      su2double beta = config->Get_Int_Coeffs(0);
      //      //  su2double gamma =  config->Get_Int_Coeffs(1);
      //      su2double alpha_f = config->Get_Int_Coeffs(2), alpha_m =  config->Get_Int_Coeffs(3);
      //
      //      a_dt[0]= (1 / (beta*pow(deltaT,2.0))) * ((1 - alpha_m) / (1 - alpha_f)) ;
      //      a_dt[1]= 0.0 ;
      //      a_dt[2]= (1 - alpha_m) / (beta*deltaT);
      //      a_dt[3]= ((1 - 2*beta)*(1-alpha_m) / (2*beta)) - alpha_m;
      //      a_dt[4]= 0.0;
      //      a_dt[5]= 0.0;
      //      a_dt[6]= deltaT * (1-delta);
      //      a_dt[7]= delta * deltaT;
      //      a_dt[8]= (1 - alpha_m) / (beta*pow(deltaT,2.0));

      break;
  }
}

void CFEASolver::BCClamped(CGeometry* geometry, const CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  const bool dynamic = config->GetTimeDomain();
  const su2double zeros[MAXNVAR] = {0.0};

  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
    /*--- Get node index ---*/
    auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Set and enforce solution at current and previous time-step ---*/
    nodes->SetSolution(iPoint, zeros);

    if (dynamic) {
      nodes->SetSolutionVel(iPoint, zeros);
      nodes->SetSolutionAccel(iPoint, zeros);
      nodes->SetSolutionTimeN(iPoint, zeros);
      nodes->SetSolutionVelTimeN(iPoint, zeros);
      nodes->SetSolutionAccelTimeN(iPoint, zeros);
    }

    /*--- Set and enforce 0 solution for mesh deformation ---*/
    nodes->SetBoundDisp(iPoint, zeros);

    linSysSol.SetBlock(iPoint, zeros);
    if (linSysReact.GetLocSize() > 0) linSysReact.SetBlock(iPoint, zeros);
    jacobian.EnforceSolutionAtNode(iPoint, zeros, linSysRes);
  }
}

void CFEASolver::BCClampedPost(CGeometry* geometry, const CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  bool dynamic = config->GetTimeDomain();

  su2double zeros[MAXNVAR] = {0.0};

  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
    /*--- Get node index ---*/
    auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    nodes->SetSolution(iPoint, zeros);

    if (dynamic) {
      nodes->SetSolutionVel(iPoint, zeros);
      nodes->SetSolutionAccel(iPoint, zeros);
    }
  }
}

namespace {
/*--- Helper for BC_Sym_Plane ---*/
template <typename Read, typename Write>
void SubtractProjection(unsigned short nDim, const su2double* n, const Read& read, const Write& write) {
  su2double tmp[3] = {};
  for (auto iDim = 0u; iDim < nDim; ++iDim) tmp[iDim] = read(iDim);
  const su2double proj = DotProduct(nDim, tmp, n);
  for (auto iDim = 0u; iDim < nDim; ++iDim) {
    tmp[iDim] -= proj * n[iDim];
    write(iDim, tmp[iDim]);
  }
}
}  // namespace

void CFEASolver::BCSymPlane(CGeometry* geometry, const CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  if (geometry->GetnElemBound(marker) == 0) return;
  const bool dynamic = config->GetTimeDomain();

  /*--- Determine axis of symmetry based on the normal of the first element in the marker. ---*/
  const su2double* nodeCoord[MAXNNODE_2D] = {nullptr};

  const bool quad = (geometry->bound[marker][0]->GetVTKType() == QUADRILATERAL);
  const unsigned short nNodes = quad ? 4 : nDim;

  for (auto iNode = 0u; iNode < nNodes; iNode++) {
    auto iPoint = geometry->bound[marker][0]->GetNode(iNode);
    nodeCoord[iNode] = geometry->nodes->GetCoord(iPoint);
  }
  su2double normal[MAXNDIM] = {0.0};

  switch (nNodes) {
    case 2:
      LineNormal(nodeCoord, normal);
      break;
    case 3:
      TriangleNormal(nodeCoord, normal);
      break;
    case 4:
      QuadrilateralNormal(nodeCoord, normal);
      break;
  }
  const su2double area = Norm(int(MAXNDIM), normal);
  for (auto iDim = 0u; iDim < MAXNDIM; ++iDim) normal[iDim] /= area;

  /*--- Impose zero displacement perpendicular to the symmetry plane. ---*/

  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
    /*--- Get node index ---*/
    const auto iPoint = geometry->vertex[marker][iVertex]->GetNode();

    /*--- Set and enforce solution at current and previous time-step ---*/
#define SUBTRACT_PROJECTION(READ, WRITE)                                            \
  SubtractProjection(                                                               \
      nDim, normal, [&](unsigned short iDim) { return nodes->READ(iPoint, iDim); }, \
      [&](unsigned short iDim, const su2double& x) { nodes->WRITE(iPoint, iDim, x); });
    SUBTRACT_PROJECTION(GetSolution, SetSolution)
    if (dynamic) {
      SUBTRACT_PROJECTION(GetSolutionVel, SetSolutionVel)
      SUBTRACT_PROJECTION(GetSolutionAccel, SetSolutionAccel)
      SUBTRACT_PROJECTION(GetSolutionTimeN, SetSolutionTimeN)
      SUBTRACT_PROJECTION(GetSolutionVelTimeN, SetSolutionVelTimeN)
      SUBTRACT_PROJECTION(GetSolutionAccelTimeN, SetSolutionAccelTimeN)
    }

    /*--- Set and enforce 0 solution for mesh deformation ---*/
    SUBTRACT_PROJECTION(GetBoundDisp, SetBoundDisp)
#undef SUBTRACT_PROJECTION

    SubtractProjection(
        nDim, normal, [&](unsigned short iDim) { return linSysSol(iPoint, iDim); },
        [&](unsigned short iDim, const su2double& x) { linSysSol(iPoint, iDim) = x; });
    if (linSysReact.GetLocSize() > 0) {
      SubtractProjection(
          nDim, normal, [&](unsigned short iDim) { return linSysReact(iPoint, iDim); },
          [&](unsigned short iDim, const su2double& x) { linSysReact(iPoint, iDim) = x; });
    }
    jacobian.EnforceZeroProjection(iPoint, normal, linSysRes);
  }
}

void CFEASolver::BCDispDir(CGeometry* geometry, const CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  unsigned short iDim;

  auto tagBound = config->GetMarkerAllTagBound(marker);
  su2double dispDirVal = config->GetDispDirValue(tagBound);
  su2double dispDirMult = config->GetDispDirMultiplier(tagBound);
  const su2double* dispDirLocal = config->GetDispDir(tagBound);
  su2double dispDirMod = Norm(nDim, dispDirLocal);

  su2double currentTime = config->GetCurrentUnstTime();
  su2double rampTime = config->GetRampTime();
  su2double modAmpl = ComputeLoadCoefficient(currentTime, rampTime, config);

  su2double totalDisp = modAmpl * dispDirVal * dispDirMult / dispDirMod;

  su2double dispDir[MAXNVAR] = {0.0};
  for (iDim = 0; iDim < nDim; iDim++) dispDir[iDim] = totalDisp * dispDirLocal[iDim];

  for (auto iVertex = 0ul; iVertex < geometry->nVertex[marker]; iVertex++) {
    /*--- Get node index. ---*/
    auto iNode = geometry->vertex[marker][iVertex]->GetNode();

    /*--- The solution is incremental so we need to
     *    subtract the current displacement. ---*/
    for (iDim = 0; iDim < nDim; iDim++) linSysSol(iNode, iDim) = dispDir[iDim] - nodes->GetSolution(iNode, iDim);

    /*--- Enforce the solution. ---*/
    jacobian.EnforceSolutionAtNode(iNode, linSysSol.GetBlock(iNode), linSysRes);
  }
}

template <class T, class U, su2enable_if<is_same<T, U>::value> = 0>
CSysVector<T> ComputeLinearResidual(const CSysMatrix<T>& a, const CSysVector<U>& x, const CSysVector<U>& b) {
  CSysVector<T> r(x.GetNBlk(), x.GetNBlkDomain(), x.GetNVar(), nullptr);
  SU2_OMP_PARALLEL { a.ComputeResidual(x, b, r); }
  END_SU2_OMP_PARALLEL
  return r;
}

template <class T, class U, su2enable_if<!is_same<T, U>::value> = 0>
CSysVector<T> ComputeLinearResidual(const CSysMatrix<T>& a, const CSysVector<U>& x, const CSysVector<U>& b) {
  /*--- Different types of a and x/b, use temporaries to interface with a. ---*/
  const auto nVar = x.GetNVar();
  const auto nBlk = x.GetNBlk();
  const auto nBlkDom = x.GetNBlkDomain();
  CSysVector<T> r(nBlk, nBlkDom, nVar, nullptr);
  CSysVector<T> xtmp(nBlk, nBlkDom, nVar, nullptr);
  CSysVector<T> btmp(nBlk, nBlkDom, nVar, nullptr);
  SU2_OMP_PARALLEL {
    xtmp.PassiveCopy(x);
    btmp.PassiveCopy(b);
    a.ComputeResidual(xtmp, btmp, r);
  }
  END_SU2_OMP_PARALLEL
  return r;
}

void CFEASolver::Postprocessing(CGeometry* geometry, CConfig* config, bool ofCompMode) {
  SU2_ZONE_SCOPED

  /*--- Compute the objective function. ---*/

  const auto kindObjFunc = config->GetKindObjFunc();
  const bool penalty = ((kindObjFunc == REFERENCE_GEOMETRY) || (kindObjFunc == REFERENCE_NODE)) &&
                       ((config->GetDVFEA() == YOUNG_MODULUS) || (config->GetDVFEA() == DENSITY_VAL));

  auto computeAllFunctions = [&]() {
    /*--- Compute stresses for monitoring and output. ---*/
    ComputeNodalStress(geometry, config);

    /*--- Compute functions for monitoring and output. ---*/
    ComputeOFRefNode(geometry, config);
    ComputeOFCompliance(geometry, config);
    if (config->GetRefGeom()) ComputeOFRefGeom(geometry, config);
    if (config->GetTopologyOptimization()) ComputeOFVolFrac(geometry, config);
  };

  if (ofCompMode) {
    if (penalty) StiffnessPenalty(geometry, config);

    switch (kindObjFunc) {
      case REFERENCE_GEOMETRY:
        ComputeOFRefGeom(geometry, config);
        break;
      case REFERENCE_NODE:
        ComputeOFRefNode(geometry, config);
        break;
      case VOLUME_FRACTION:
        ComputeOFVolFrac(geometry, config);
        break;
      case TOPOL_DISCRETENESS:
        ComputeOFVolFrac(geometry, config);
        break;
      case TOPOL_COMPLIANCE:
        ComputeOFCompliance(geometry, config);
        break;
      case STRESS_PENALTY:
        ComputeNodalStress(geometry, config);
        break;
      case CUSTOM_OBJFUNC:
        /*--- No easy way to know, so compute everything. ---*/
        computeAllFunctions();
        break;
    }
    return;
  }

  if (!config->GetDiscreteAdjoint()) {
    if (penalty) StiffnessPenalty(geometry, config);
    computeAllFunctions();
  }

  /*--- Residuals do not have to be computed while recording. ---*/
  if (config->GetDiscreteAdjoint() && AD::TapeActive()) return;

  if (config->GetGeometricConditions() == StructDeformation::LARGE) {
    /*--- For nonlinear analysis we have 3 convergence criteria: ---*/
    /*--- UTOL = norm(Delta_U(k)): ABSOLUTE, norm of the incremental displacements ---*/
    /*--- RTOL = norm(Residual(k): ABSOLUTE, norm of the residual (T-F) ---*/
    /*--- ETOL = Delta_U(k) * Residual(k): ABSOLUTE, energy norm ---*/

    SU2_OMP_PARALLEL {
      su2double utol = linSysSol.norm();
      su2double rtol = linSysRes.norm();
      su2double etol = fabs(linSysSol.dot(linSysRes));

      SU2_OMP_MASTER {
        convCheck[0] = utol;
        convCheck[1] = rtol;
        convCheck[2] = etol;
      }
      END_SU2_OMP_MASTER
    }
    END_SU2_OMP_PARALLEL
  } else {
    /*--- If the problem is linear, the only check we do is the RMS of the residuals. ---*/
    /*---  Compute the residual Ax-f ---*/

    const auto residualAux = ComputeLinearResidual(jacobian, linSysSol, linSysRes);

    SU2_OMP_PARALLEL {
      /*--- Compute the residual. ---*/
      su2double resMax[MAXNVAR] = {0.0}, resRMS[MAXNVAR] = {0.0};
      unsigned long idxMax[MAXNVAR] = {0};

      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (auto iPoint = 0ul; iPoint < nPointDomain; iPoint++) {
        for (auto iVar = 0ul; iVar < nVar; iVar++) {
          /*--- "Add" residual at (iPoint,iVar) to local residual variables. ---*/
          ResidualReductionsPerThread(iPoint, iVar, residualAux(iPoint, iVar), resRMS, resMax, idxMax);
        }
      }
      END_SU2_OMP_FOR

      /*--- "Add" residuals from all threads to global residual variables. ---*/
      ResidualReductionsFromAllThreads(geometry, config, resRMS, resMax, idxMax);

      SU2_OMP_MASTER {
        convCheck[0] = residualRMS[0];
        convCheck[1] = residualRMS[1];
        convCheck[2] = nDim == 3 ? residualRMS[2] : 0;
      }
      END_SU2_OMP_MASTER
    }
    END_SU2_OMP_PARALLEL
  }
}

void CFEASolver::BCNormalLoad(CGeometry* geometry, const CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  /*--- Determine whether the load conditions are applied in the reference or in the current configuration. ---*/

  const bool nonlinearAnalysis = (config->GetGeometricConditions() == StructDeformation::LARGE);

  /*--- Retrieve the normal pressure and the application conditions for the considered boundary. ---*/

  su2double currentTime = config->GetCurrentUnstTime();
  su2double rampTime = config->GetRampTime();
  su2double modAmpl = ComputeLoadCoefficient(currentTime, rampTime, config);

  su2double normalLoad = config->GetLoadValue(config->GetMarkerAllTagBound(marker));
  const su2double totalLoad = modAmpl * normalLoad;

  /*--- Continue only if there is a load applied, to reduce computational cost. ---*/

  if (totalLoad == 0.0) return;

  for (unsigned long iElem = 0; iElem < geometry->GetnElemBound(marker); iElem++) {
    unsigned short iNode, iDim;
    unsigned long indexNode[MAXNNODE_2D] = {0};
    su2double nodeCoordRef[MAXNNODE_2D][MAXNDIM] = {{0.0}};
    su2double nodeCoordCurr[MAXNNODE_2D][MAXNDIM] = {{0.0}};

    /*--- Identify the kind of boundary element. ---*/

    bool quad = (geometry->bound[marker][iElem]->GetVTKType() == QUADRILATERAL);
    unsigned short nNodes = quad ? 4 : nDim;

    /*--- Retrieve the boundary reference and current coordinates. ---*/

    for (iNode = 0; iNode < nNodes; iNode++) {
      indexNode[iNode] = geometry->bound[marker][iElem]->GetNode(iNode);

      for (iDim = 0; iDim < nDim; iDim++) {
        su2double valCoord = GetValCoord(geometry, indexNode[iNode], iDim);
        nodeCoordRef[iNode][iDim] = valCoord;

        if (nonlinearAnalysis) {
          valCoord += nodes->GetSolution(indexNode[iNode], iDim);
          nodeCoordCurr[iNode][iDim] = valCoord;
        }
      }
    }

    /*--- Compute area vectors in reference and current configurations. ---*/

    su2double normalRef[MAXNDIM] = {0.0};
    su2double normalCurr[MAXNDIM] = {0.0};

    switch (nNodes) {
      case 2:
        LineNormal(nodeCoordRef, normalRef);
        break;
      case 3:
        TriangleNormal(nodeCoordRef, normalRef);
        break;
      case 4:
        QuadrilateralNormal(nodeCoordRef, normalRef);
        break;
    }

    if (nonlinearAnalysis) {
      switch (nNodes) {
        case 2:
          LineNormal(nodeCoordCurr, normalCurr);
          break;
        case 3:
          TriangleNormal(nodeCoordCurr, normalCurr);
          break;
        case 4:
          QuadrilateralNormal(nodeCoordCurr, normalCurr);
          break;
      }
    }

    /*--- Use a reference normal from one of the points to decide if computed normal needs to be flipped. ---*/

    auto referenceVertex = geometry->nodes->GetVertex(indexNode[0], marker);
    const su2double* referenceNormal = geometry->vertex[marker][referenceVertex]->GetNormal();

    su2double dot = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) dot += normalRef[iDim] * referenceNormal[iDim];

    su2double sign = (dot < 0.0) ? -1.0 : 1.0;

    /*--- Compute the load vector (overwrites one of the normals). ---*/

    su2double* load = nonlinearAnalysis ? normalCurr : normalRef;

    for (iDim = 0; iDim < nDim; iDim++) load[iDim] *= sign * totalLoad / su2double(nNodes);

    /*--- Update surface load for each node of the boundary element. ---*/

    for (iNode = 0; iNode < nNodes; iNode++) nodes->AddSurfaceLoadRes(indexNode[iNode], load);
  }
}

void CFEASolver::BCDirLoad(CGeometry* geometry, const CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  auto tagBound = config->GetMarkerAllTagBound(marker);
  su2double loadDirVal = config->GetLoadDirValue(tagBound);
  su2double loadDirMult = config->GetLoadDirMultiplier(tagBound);
  const su2double* loadDirLocal = config->GetLoadDir(tagBound);

  /*--- Compute the norm of the vector that was passed in the config file. ---*/
  su2double loadNorm = Norm(nDim, loadDirLocal);

  su2double currentTime = config->GetCurrentUnstTime();
  su2double rampTime = config->GetRampTime();
  su2double modAmpl = ComputeLoadCoefficient(currentTime, rampTime, config);

  const su2double totalLoad = modAmpl * loadDirVal * loadDirMult / loadNorm;

  for (unsigned long iElem = 0; iElem < geometry->GetnElemBound(marker); iElem++) {
    unsigned short iNode, iDim;
    unsigned long indexNode[MAXNNODE_2D] = {0};

    const su2double* nodeCoord[MAXNNODE_2D] = {nullptr};

    /*--- Identify the kind of boundary element. ---*/

    bool quad = (geometry->bound[marker][iElem]->GetVTKType() == QUADRILATERAL);
    unsigned short nNodes = quad ? 4 : nDim;

    /*--- Retrieve the boundary reference coordinates. ---*/

    for (iNode = 0; iNode < nNodes; iNode++) {
      indexNode[iNode] = geometry->bound[marker][iElem]->GetNode(iNode);
      nodeCoord[iNode] = geometry->nodes->GetCoord(indexNode[iNode]);
    }

    /*--- Compute area of the boundary element. ---*/

    su2double normal[MAXNDIM] = {0.0};

    switch (nNodes) {
      case 2:
        LineNormal(nodeCoord, normal);
        break;
      case 3:
        TriangleNormal(nodeCoord, normal);
        break;
      case 4:
        QuadrilateralNormal(nodeCoord, normal);
        break;
    }

    su2double area = Norm(int(MAXNDIM), normal);

    /*--- Compute load vector and update surface load for each node of the boundary element. ---*/

    su2double* load = normal;

    for (iDim = 0; iDim < nDim; ++iDim) load[iDim] = loadDirLocal[iDim] * totalLoad * area / su2double(nNodes);

    for (iNode = 0; iNode < nNodes; iNode++) nodes->AddSurfaceLoadRes(indexNode[iNode], load);
  }
}

void CFEASolver::BCDamper(CGeometry* geometry, const CConfig* config, unsigned short marker) {
  SU2_ZONE_SCOPED

  const su2double dampConst = config->GetDamperConstant(config->GetMarkerAllTagBound(marker));

  for (auto iElem = 0ul; iElem < geometry->GetnElemBound(marker); iElem++) {
    unsigned short iNode, iDim;
    unsigned long indexNode[MAXNNODE_2D] = {0};

    su2double nodeCoord[MAXNNODE_2D][MAXNDIM] = {{0.0}};

    bool quad = (geometry->bound[marker][iElem]->GetVTKType() == QUADRILATERAL);
    unsigned short nNodes = quad ? 4 : nDim;

    /*--- Retrieve the boundary current coordinates. ---*/

    for (iNode = 0; iNode < nNodes; iNode++) {
      auto iPoint = geometry->bound[marker][iElem]->GetNode(iNode);
      indexNode[iNode] = iPoint;

      for (iDim = 0; iDim < nVar; iDim++)
        nodeCoord[iNode][iDim] = geometry->nodes->GetCoord(iPoint, iDim) + nodes->GetSolution(iPoint, iDim);
    }

    /*--- Compute the area of the surface element. ---*/

    su2double normal[MAXNDIM] = {0.0};

    switch (nNodes) {
      case 2:
        LineNormal(nodeCoord, normal);
        break;
      case 3:
        TriangleNormal(nodeCoord, normal);
        break;
      case 4:
        QuadrilateralNormal(nodeCoord, normal);
        break;
    }

    su2double area = Norm(int(MAXNDIM), normal);

    /*--- Compute damping forces. ---*/

    su2double dampCoeff = -1.0 * area * dampConst / su2double(nNodes);

    for (iNode = 0; iNode < nNodes; ++iNode) {
      auto iPoint = indexNode[iNode];

      /*--- Writing over the normal. --*/
      su2double* force = normal;
      for (iDim = 0; iDim < nVar; iDim++) force[iDim] = dampCoeff * nodes->GetSolutionVel(iPoint, iDim);

      nodes->AddSurfaceLoadRes(iPoint, force);
    }
  }
}

su2double CFEASolver::ComputeLoadCoefficient(su2double currentTime, su2double rampTime, const CConfig* config) {
  SU2_ZONE_SCOPED

  su2double loadCoeff = 1.0;

  bool rampLoad = config->GetRampLoad();
  bool sineLoad = config->GetSineLoad();
  bool rampAndRelease = config->GetRampAndReleaseLoad();

  bool restart = config->GetRestart();  // Restart analysis
  bool fsi = config->GetFSISimulation();
  bool statFsi = !config->GetTimeDomain();

  /*--- This offset introduces the ramp load in dynamic cases starting from the restart point. ---*/
  bool offset = (restart && fsi && (!statFsi));
  su2double deltaT = config->GetDeltaUnstTime();
  su2double offsetTime = offset ? deltaT * (config->GetRestartIter() - 1) : su2double(0.0);

  /*--- Polynomial functions from https://en.wikipedia.org/wiki/Smoothstep ---*/

  if ((rampLoad) && (rampTime > 0.0)) {
    su2double transferTime = (currentTime - offsetTime) / rampTime;

    switch (config->GetDynamicLoadTransfer()) {
      case INSTANTANEOUS:
        loadCoeff = 1.0;
        break;
      case POL_ORDER_1:
        loadCoeff = transferTime;
        break;
      case POL_ORDER_3:
        loadCoeff = -2.0 * pow(transferTime, 3.0) + 3.0 * pow(transferTime, 2.0);
        break;
      case POL_ORDER_5:
        loadCoeff = 6.0 * pow(transferTime, 5.0) - 15.0 * pow(transferTime, 4.0) + 10 * pow(transferTime, 3.0);
        break;
      case SIGMOID_10:
        loadCoeff = (1 / (1 + exp(-1.0 * 10.0 * (transferTime - 0.5))));
        break;
      case SIGMOID_20:
        loadCoeff = (1 / (1 + exp(-1.0 * 20.0 * (transferTime - 0.5))));
        break;
    }

    if (transferTime > 1.0) loadCoeff = 1.0;

    loadCoeff = max(loadCoeff, 0.0);
    loadCoeff = min(loadCoeff, 1.0);

  } else if (sineLoad) {
    /*--- Retrieve amplitude, frequency (Hz) and phase (rad) ---*/
    su2double sineAmp = config->GetLoadSine()[0];
    su2double sineFreq = config->GetLoadSine()[1];
    su2double sinePhase = config->GetLoadSine()[2];

    loadCoeff = sineAmp * sin(2 * PI_NUMBER * sineFreq * currentTime + sinePhase);
  }

  /*--- Add possibility to release the load after the ramp---*/
  if ((rampAndRelease) && (currentTime > rampTime)) {
    loadCoeff = 0.0;
  }

  /*--- Store the force coefficient ---*/

  SetForceCoeff(loadCoeff);

  return loadCoeff;
}

void CFEASolver::ImplicitNewmarkIteration(const CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  const bool firstIter = (config->GetInnerIter() == 0);
  const bool dynamic = (config->GetTimeDomain());
  const bool linearAnalysis = (config->GetGeometricConditions() == StructDeformation::SMALL);
  const bool nonlinearAnalysis = (config->GetGeometricConditions() == StructDeformation::LARGE);
  const bool newtonRaphson = (config->GetKindSpaceIteSchemeFEA() == StructSpaceIte::NEWTON);

  /*--- For simplicity, no incremental loading is handled with increment of 1. ---*/
  const su2double loadIncr = config->GetIncrementalLoad() ? loadIncrement : su2double(1.0);

  SU2_OMP_PARALLEL {
    unsigned long iPoint;
    unsigned short iVar;

    /*--- Loads common to static and dynamic problems. ---*/

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (iPoint = 0; iPoint < nPoint; iPoint++) {
      /*--- External surface load contribution. ---*/

      for (iVar = 0; iVar < nVar; iVar++) {
        linSysRes(iPoint, iVar) += loadIncr * nodes->GetSurfaceLoadRes(iPoint, iVar);
      }

      /*--- Body forces contribution (dead load). ---*/

      if (bodyForces) {
        for (iVar = 0; iVar < nVar; iVar++) {
          linSysRes(iPoint, iVar) += loadIncr * nodes->GetBodyForcesRes(iPoint, iVar);
        }
      }

      /*--- FSI contribution (flow loads). ---*/

      for (iVar = 0; iVar < nVar; iVar++) {
        linSysRes(iPoint, iVar) += loadIncr * nodes->GetFlowTraction(iPoint, iVar);
      }
    }
    END_SU2_OMP_FOR

    /*--- Dynamic contribution. ---*/

    if (dynamic) {
      /*--- Add the mass matrix contribution to the Jacobian. ---*/

      /*
       * If the problem is nonlinear, we need to add the Mass Matrix contribution to the Jacobian at the beginning
       * of each time step. If the solution method is Newton Rapshon, we repeat this step at the beginning of each
       * iteration, as the Jacobian is recomputed.
       *
       * If the problem is linear, we add the Mass Matrix contribution to the Jacobian everytime because for
       * correct differentiation the Jacobian is recomputed every time step.
       *
       */
      if ((nonlinearAnalysis && (newtonRaphson || firstIter)) || linearAnalysis) {
        jacobian.MatrixMatrixAddition(SU2_TYPE::GetValue(aDt[0]), massMatrix);
      }

      /*--- Loop over all points, and set aux vector TimeRes_Aux = a0*U+a2*U'+a3*U'' ---*/
      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (iPoint = 0; iPoint < nPoint; iPoint++) {
        for (iVar = 0; iVar < nVar; iVar++) {
          timeResAux(iPoint, iVar) = aDt[0] * nodes->GetSolutionTimeN(iPoint, iVar) -      // a0*U(t)
                                     aDt[0] * nodes->GetSolution(iPoint, iVar) +           // a0*U(t+dt)(k-1)
                                     aDt[2] * nodes->GetSolutionVelTimeN(iPoint, iVar) +   // a2*U'(t)
                                     aDt[3] * nodes->GetSolutionAccelTimeN(iPoint, iVar);  // a3*U''(t)
        }
      }
      END_SU2_OMP_FOR

      /*--- Add M*TimeRes_Aux to the residual. ---*/
      ComputeMassRes(geometry, config);
      linSysRes += timeRes;
    }
  }
  END_SU2_OMP_PARALLEL
}

void CFEASolver::ImplicitNewmarkUpdate(const CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  const bool dynamic = (config->GetTimeDomain());

  SU2_OMP_PARALLEL {
    unsigned long iPoint;
    unsigned short iVar;

    /*--- Update solution. ---*/

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (iPoint = 0; iPoint < nPoint; iPoint++) {
      /*--- Displacement component of the solution. ---*/
      for (iVar = 0; iVar < nVar; iVar++) nodes->AddDeltaSolution(iPoint, iVar, linSysSol(iPoint, iVar));
    }
    END_SU2_OMP_FOR

    if (dynamic) {
      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (iPoint = 0; iPoint < nPoint; iPoint++) {
        for (iVar = 0; iVar < nVar; iVar++) {
          /*--- Acceleration component of the solution. ---*/
          /*--- U''(t+dt) = a0*(U(t+dt)-U(t))+a2*(U'(t))+a3*(U''(t)) ---*/

          su2double sol = aDt[0] * (nodes->GetSolution(iPoint, iVar) - nodes->GetSolutionTimeN(iPoint, iVar)) -
                          aDt[2] * nodes->GetSolutionVelTimeN(iPoint, iVar) -
                          aDt[3] * nodes->GetSolutionAccelTimeN(iPoint, iVar);

          nodes->SetSolutionAccel(iPoint, iVar, sol);

          /*--- Velocity component of the solution. ---*/
          /*--- U'(t+dt) = U'(t)+ a6*(U''(t)) + a7*(U''(t+dt)) ---*/

          sol = nodes->GetSolutionVelTimeN(iPoint, iVar) + aDt[6] * nodes->GetSolutionAccelTimeN(iPoint, iVar) +
                aDt[7] * nodes->GetSolutionAccel(iPoint, iVar);

          nodes->SetSolutionVel(iPoint, iVar, sol);
        }
      }
      END_SU2_OMP_FOR
    }
  }
  END_SU2_OMP_PARALLEL
}

void CFEASolver::ImplicitNewmarkRelaxation(const CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  const bool dynamic = (config->GetTimeDomain());

  SU2_OMP_PARALLEL {
    unsigned long iPoint;
    unsigned short iVar;

    /*--- Update solution and set it to be the solution after applying relaxation. ---*/
    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (iPoint = 0; iPoint < nPoint; iPoint++) {
      nodes->SetSolution(iPoint, nodes->GetSolutionPred(iPoint));
      nodes->SetSolutionPredOld(iPoint, nodes->GetSolution(iPoint));
    }
    END_SU2_OMP_FOR

    if (dynamic) {
      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (iPoint = 0; iPoint < nPoint; iPoint++) {
        for (iVar = 0; iVar < nVar; iVar++) {
          /*--- Acceleration component of the solution ---*/
          /*--- U''(t+dt) = a0*(U(t+dt)-U(t))+a2*(U'(t))+a3*(U''(t)) ---*/

          su2double sol = aDt[0] * (nodes->GetSolution(iPoint, iVar) - nodes->GetSolutionTimeN(iPoint, iVar)) -
                          aDt[2] * nodes->GetSolutionVelTimeN(iPoint, iVar) -
                          aDt[3] * nodes->GetSolutionAccelTimeN(iPoint, iVar);

          nodes->SetSolutionAccel(iPoint, iVar, sol);

          /*--- Velocity component of the solution ---*/
          /*--- U'(t+dt) = U'(t)+ a6*(U''(t)) + a7*(U''(t+dt)) ---*/

          sol = nodes->GetSolutionVelTimeN(iPoint, iVar) + aDt[6] * nodes->GetSolutionAccelTimeN(iPoint, iVar) +
                aDt[7] * nodes->GetSolutionAccel(iPoint, iVar);

          nodes->SetSolutionVel(iPoint, iVar, sol);
        }
      }
      END_SU2_OMP_FOR
    }
  }
  END_SU2_OMP_PARALLEL
}

void CFEASolver::GeneralizedAlphaIteration(const CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  const bool firstIter = (config->GetInnerIter() == 0);
  const bool dynamic = (config->GetTimeDomain());
  const bool linearAnalysis = (config->GetGeometricConditions() == StructDeformation::SMALL);
  const bool nonlinearAnalysis = (config->GetGeometricConditions() == StructDeformation::LARGE);
  const bool newtonRaphson = (config->GetKindSpaceIteSchemeFEA() == StructSpaceIte::NEWTON);

  /*--- Blend between previous and current timestep. ---*/
  const su2double alphaF = config->GetIntCoeffs(2);

  /*--- For simplicity, no incremental loading is handled with increment of 1. ---*/
  const su2double loadIncr = config->GetIncrementalLoad() ? loadIncrement : su2double(1.0);

  SU2_OMP_PARALLEL {
    unsigned long iPoint;
    unsigned short iVar;

    /*--- Loads for static problems. ---*/
    if (!dynamic) {
      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (iPoint = 0; iPoint < nPoint; iPoint++) {
        /*--- External surface load contribution. ---*/

        for (iVar = 0; iVar < nVar; iVar++) {
          linSysRes(iPoint, iVar) += loadIncr * nodes->GetSurfaceLoadRes(iPoint, iVar);
        }

        /*--- Body forces contribution (dead load). ---*/

        if (bodyForces) {
          for (iVar = 0; iVar < nVar; iVar++) {
            linSysRes(iPoint, iVar) += loadIncr * nodes->GetBodyForcesRes(iPoint, iVar);
          }
        }

        /*--- FSI contribution (flow loads). ---*/

        for (iVar = 0; iVar < nVar; iVar++) {
          linSysRes(iPoint, iVar) += loadIncr * nodes->GetFlowTraction(iPoint, iVar);
        }
      }
      END_SU2_OMP_FOR
    }

    /*--- Loads for dynamic problems. ---*/

    if (dynamic) {
      /*--- Add the mass matrix contribution to the Jacobian. ---*/

      /*--- See notes on logic in ImplicitNewmark_Iteration(). ---*/
      if ((nonlinearAnalysis && (newtonRaphson || firstIter)) || linearAnalysis) {
        jacobian.MatrixMatrixAddition(SU2_TYPE::GetValue(aDt[0]), massMatrix);
      }

      /*--- Loop over all points, and set aux vector TimeRes_Aux = a0*U+a2*U'+a3*U'' ---*/
      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (iPoint = 0; iPoint < nPoint; iPoint++) {
        for (iVar = 0; iVar < nVar; iVar++) {
          timeResAux(iPoint, iVar) = aDt[0] * nodes->GetSolutionTimeN(iPoint, iVar) -      // a0*U(t)
                                     aDt[0] * nodes->GetSolution(iPoint, iVar) +           // a0*U(t+dt)(k-1)
                                     aDt[2] * nodes->GetSolutionVelTimeN(iPoint, iVar) +   // a2*U'(t)
                                     aDt[3] * nodes->GetSolutionAccelTimeN(iPoint, iVar);  // a3*U''(t)
        }
      }
      END_SU2_OMP_FOR

      /*--- Add M*TimeRes_Aux to the residual. ---*/
      ComputeMassRes(geometry, config);
      linSysRes += timeRes;
      SU2_OMP_BARRIER

      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (iPoint = 0; iPoint < nPoint; iPoint++) {
        /*--- External surface load contribution ---*/

        for (iVar = 0; iVar < nVar; iVar++) {
          linSysRes(iPoint, iVar) += loadIncr * ((1 - alphaF) * nodes->GetSurfaceLoadRes(iPoint, iVar) +
                                                 alphaF * nodes->GetSurfaceLoadResN(iPoint, iVar));
        }

        /*--- Add the contribution to the residual due to body forces.
         *--- It is constant over time, so it's not necessary to distribute it. ---*/

        if (bodyForces) {
          for (iVar = 0; iVar < nVar; iVar++) {
            linSysRes(iPoint, iVar) += loadIncr * nodes->GetBodyForcesRes(iPoint, iVar);
          }
        }

        /*--- Add FSI contribution. ---*/

        for (iVar = 0; iVar < nVar; iVar++) {
          linSysRes(iPoint, iVar) += loadIncr * ((1 - alphaF) * nodes->GetFlowTraction(iPoint, iVar) +
                                                 alphaF * nodes->GetFlowTractionN(iPoint, iVar));
        }
      }
      END_SU2_OMP_FOR
    }
  }
  END_SU2_OMP_PARALLEL
}

void CFEASolver::GeneralizedAlphaUpdateDisp(const CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Update displacement components of the solution. ---*/

  SU2_OMP_PARALLEL_(for schedule(static,omp_chunk_size))
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++)
    for (unsigned short iVar = 0; iVar < nVar; iVar++) nodes->AddDeltaSolution(iPoint, iVar, linSysSol(iPoint, iVar));
  END_SU2_OMP_PARALLEL
}

void CFEASolver::GeneralizedAlphaUpdateSolution(const CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  const su2double alphaF = config->GetIntCoeffs(2);
  const su2double alphaM = config->GetIntCoeffs(3);

  /*--- Compute solution at t_n+1, and update velocities and accelerations ---*/

  SU2_OMP_PARALLEL_(for schedule(static,omp_chunk_size))
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
    unsigned short iVar;

    for (iVar = 0; iVar < nVar; iVar++) {
      /*--- Compute the solution from the previous time step and the solution computed at t+1-alphaF ---*/
      /*--- U(t+dt) = 1/alphaF*(U(t+1-alphaF)-alphaF*U(t)) ---*/

      su2double sol =
          (1 / (1 - alphaF)) * (nodes->GetSolution(iPoint, iVar) - alphaF * nodes->GetSolutionTimeN(iPoint, iVar));

      nodes->SetSolution(iPoint, iVar, sol);
    }

    for (iVar = 0; iVar < nVar; iVar++) {
      /*--- Acceleration component of the solution ---*/
      /*--- U''(t+dt-alphaM) = a8*(U(t+dt)-U(t))+a2*(U'(t))+a3*(U''(t)) ---*/

      su2double tmp = aDt[8] * (nodes->GetSolution(iPoint, iVar) - nodes->GetSolutionTimeN(iPoint, iVar)) -
                      aDt[2] * nodes->GetSolutionVelTimeN(iPoint, iVar) -
                      aDt[3] * nodes->GetSolutionAccelTimeN(iPoint, iVar);

      /*--- Compute the solution from the previous time step and the solution computed at t+1-alphaF ---*/
      /*--- U''(t+dt) = 1/alphaM*(U''(t+1-alphaM)-alphaM*U''(t)) ---*/

      su2double sol = (1 / (1 - alphaM)) * (tmp - alphaM * nodes->GetSolutionAccelTimeN(iPoint, iVar));

      nodes->SetSolutionAccel(iPoint, iVar, sol);

      /*--- Velocity component of the solution ---*/
      /*--- U'(t+dt) = U'(t)+ a6*(U''(t)) + a7*(U''(t+dt)) ---*/

      sol = nodes->GetSolutionVelTimeN(iPoint, iVar) + aDt[6] * nodes->GetSolutionAccelTimeN(iPoint, iVar) +
            aDt[7] * nodes->GetSolutionAccel(iPoint, iVar);

      nodes->SetSolutionVel(iPoint, iVar, sol);
    }
  }
  END_SU2_OMP_PARALLEL
}

void CFEASolver::GeneralizedAlphaUpdateLoads(const CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Set the load conditions of the time step n+1 as the load conditions for time step n ---*/
  nodes->SetSurfaceLoadResN();
  nodes->SetFlowTractionN();
}

void CFEASolver::SolveSystem(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  /*--- Enforce solution at some halo points possibly not covered by essential BC markers. ---*/
  CSysMatrixComms::Initiate(linSysSol, geometry, config);
  CSysMatrixComms::Complete(linSysSol, geometry, config);

  for (auto iPoint : extraVerticesToEliminate) {
    jacobian.EnforceSolutionAtNode(iPoint, linSysSol.GetBlock(iPoint), linSysRes);
  }

  SU2_OMP_PARALLEL {
    /*--- This is required for the discrete adjoint. ---*/
    SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
    for (auto i = nPointDomain * nVar; i < nPoint * nVar; ++i) linSysRes[i] = 0.0;
    END_SU2_OMP_FOR

    /*--- Solve or smooth the linear system. ---*/

    auto iter = system.Solve(jacobian, linSysRes, linSysSol, geometry, config);

    SU2_OMP_MASTER {
      SetIterLinSolver(iter);
      SetResLinSolver(system.GetResidual());
    }
    END_SU2_OMP_MASTER
    // SU2_OMP_BARRIER
  }
  END_SU2_OMP_PARALLEL
}

void CFEASolver::PredictStructDisplacement(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  const unsigned short predOrder = config->GetPredictorOrder();
  const su2double deltaT = config->GetDeltaUnstTime();
  const bool dynamic = config->GetTimeDomain();

  if (predOrder > 2 && rank == MASTER_NODE)
    cout << "Higher order predictor not implemented. Solving with order 0." << endl;

  /*--- To nPoint to avoid communication. ---*/
  SU2_OMP_PARALLEL_(for schedule(static,omp_chunk_size))
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
    unsigned short iDim;

    switch (predOrder) {
      case 1: {
        const su2double* solDisp = nodes->GetSolution(iPoint);
        const su2double* solVel = nodes->GetSolutionVel(iPoint);
        su2double valPred[MAXNVAR] = {0.0};

        for (iDim = 0; iDim < nDim; iDim++) valPred[iDim] = solDisp[iDim] + deltaT * solVel[iDim];

        nodes->SetSolutionPred(iPoint, valPred);
      } break;

      case 2: {
        const su2double* solDisp = nodes->GetSolution(iPoint);
        const su2double* solVel = nodes->GetSolutionVel(iPoint);
        const su2double* solVelTn = nodes->GetSolutionVelTimeN(iPoint);
        su2double valPred[MAXNVAR] = {0.0};

        for (iDim = 0; iDim < nDim; iDim++)
          valPred[iDim] = solDisp[iDim] + 0.5 * deltaT * (3 * solVel[iDim] - solVelTn[iDim]);

        nodes->SetSolutionPred(iPoint, valPred);
      } break;

      default: {
        nodes->SetSolutionPred(iPoint, nodes->GetSolution(iPoint));
      } break;
    }

    if (dynamic) nodes->SetSolutionVelPred(iPoint, nodes->GetSolutionVel(iPoint));
  }
  END_SU2_OMP_PARALLEL
}

void CFEASolver::ComputeAitkenCoefficient(CGeometry* geometry, const CConfig* config, unsigned long iOuterIter) {
  SU2_ZONE_SCOPED

  unsigned long iPoint, iDim;
  su2double rbufNumAitk = 0, sbufNumAitk = 0;
  su2double rbufDenAitk = 0, sbufDenAitk = 0;

  const su2double* dispPred = nullptr;
  const su2double* dispCalc = nullptr;
  const su2double* dispPredOld = nullptr;
  const su2double* dispCalcOld = nullptr;
  su2double deltaU[MAXNVAR] = {0.0}, deltaUP1[MAXNVAR] = {0.0};
  su2double deltaDeltaU[MAXNVAR] = {0.0};
  su2double wAitkDynTn1, wAitkDynMax, wAitkDynMin, wAitkDyn;

  const auto relaxMethodFSI = config->GetRelaxationMethodBGS();

  /*--- Only when there is movement, and a dynamic coefficient is requested, it makes sense to compute the Aitken's
   * coefficient ---*/

  if (relaxMethodFSI == BgsRelaxation::NONE) {
    wAitkenDyn = 1.0;

  } else if (relaxMethodFSI == BgsRelaxation::FIXED) {
    wAitkenDyn = config->GetAitkenStatRelax();

  } else if (relaxMethodFSI == BgsRelaxation::AITKEN) {
    if (iOuterIter == 0) {
      wAitkDynTn1 = wAitkenDynTn1;
      wAitkDynMax = config->GetAitkenDynMaxInit();
      wAitkDynMin = config->GetAitkenDynMinInit();

      wAitkDyn = min(wAitkDynTn1, wAitkDynMax);
      wAitkDyn = max(wAitkDyn, wAitkDynMin);

      wAitkenDyn = wAitkDyn;

    } else {
      for (iPoint = 0; iPoint < nPointDomain; iPoint++) {
        dispPred = nodes->GetSolutionPred(iPoint);
        dispPredOld = nodes->GetSolutionPredOld(iPoint);
        dispCalc = nodes->GetSolution(iPoint);
        dispCalcOld = nodes->GetSolutionOld(iPoint);

        for (iDim = 0; iDim < nDim; iDim++) {
          /*--- Compute the deltaU and deltaU_n+1 ---*/
          deltaU[iDim] = dispCalcOld[iDim] - dispPredOld[iDim];
          deltaUP1[iDim] = dispCalc[iDim] - dispPred[iDim];

          /*--- Compute the difference ---*/
          deltaDeltaU[iDim] = deltaUP1[iDim] - deltaU[iDim];

          /*--- Add numerator and denominator ---*/
          sbufNumAitk += deltaU[iDim] * deltaDeltaU[iDim];
          sbufDenAitk += deltaDeltaU[iDim] * deltaDeltaU[iDim];
        }
      }

      SU2_MPI::Allreduce(&sbufNumAitk, &rbufNumAitk, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
      SU2_MPI::Allreduce(&sbufDenAitk, &rbufDenAitk, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

      wAitkDyn = wAitkenDyn;

      if (rbufDenAitk > EPS) {
        wAitkDyn = -1.0 * wAitkDyn * rbufNumAitk / rbufDenAitk;
      }

      wAitkDyn = max(wAitkDyn, 0.1);
      wAitkDyn = min(wAitkDyn, 1.0);

      wAitkenDyn = wAitkDyn;
    }

  } else {
    if (rank == MASTER_NODE) cout << "No relaxation method used. " << endl;
  }
}

void CFEASolver::SetAitkenRelaxation(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  const su2double wAitken = wAitkenDyn;
  const bool dynamic = config->GetTimeDomain();

  /*--- To nPoint to avoid communication. ---*/
  SU2_OMP_PARALLEL_(for schedule(static,omp_chunk_size))
  for (unsigned long iPoint = 0; iPoint < nPoint; iPoint++) {
    /*--- Retrieve pointers to the predicted and calculated solutions ---*/
    const su2double* dispPred = nodes->GetSolutionPred(iPoint);
    const su2double* dispCalc = nodes->GetSolution(iPoint);

    /*--- Set predicted solution as the old predicted solution ---*/
    nodes->SetSolutionPredOld(iPoint, dispPred);

    /*--- Set calculated solution as the old solution (needed for dynamic Aitken relaxation) ---*/
    nodes->SetSolutionOld(iPoint, dispCalc);

    /*--- Apply the Aitken relaxation ---*/
    su2double newDispPred[MAXNVAR] = {0.0};
    for (unsigned short iDim = 0; iDim < nDim; iDim++)
      newDispPred[iDim] = (1.0 - wAitken) * dispPred[iDim] + wAitken * dispCalc[iDim];

    nodes->SetSolutionPred(iPoint, newDispPred);

    /*--- Set predicted velocity to update in multizone iterations ---*/
    if (dynamic) {
      su2double newVelPred[MAXNVAR] = {0.0};
      const su2double* velPred = nodes->GetSolutionVelPred(iPoint);
      const su2double* velCalc = nodes->GetSolutionVel(iPoint);
      for (unsigned short iDim = 0; iDim < nDim; iDim++)
        newVelPred[iDim] = (1.0 - wAitken) * velPred[iDim] + wAitken * velCalc[iDim];
      nodes->SetSolutionVelPred(iPoint, newVelPred);
    }
  }
  END_SU2_OMP_PARALLEL
}

void CFEASolver::OutputForwardModeGradient(const CConfig* config, bool newFile, su2double fun, su2double funAvg,
                                           su2double der, su2double derAvg) const {
  SU2_ZONE_SCOPED
  if (rank != MASTER_NODE) return;

  bool dynamic = config->GetTimeDomain();

  string fileSuffix, varName;

  switch (config->GetDirectDiff()) {
    case D_YOUNG:
      fileSuffix = "E";
      varName = "Young's modulus";
      break;
    case D_POISSON:
      fileSuffix = "Nu";
      varName = "Poisson's ratio";
      break;
    case D_RHO:
      fileSuffix = "Rho";
      varName = "structural density";
      break;
    case D_RHO_DL:
      fileSuffix = "Rho_DL";
      varName = "dead weight";
      break;
    case D_EFIELD:
      fileSuffix = "EField";
      varName = "electric field";
      break;
    case D_MACH:
      fileSuffix = "Mach";
      varName = "Mach number";
      break;
    case D_PRESSURE:
      fileSuffix = "Pressure";
      varName = "freestream pressure";
      break;
    default:
      return;
      break;
  }

  ofstream myfileRes;

  if (newFile) {
    myfileRes.open(string("Output_Direct_Diff_") + fileSuffix + string(".txt"));

    myfileRes << "Objective Function"
              << "\t";
    if (dynamic)
      myfileRes << "O. Function Averaged"
                << "\t";
    myfileRes << "Sensitivity Local"
              << "\t";
    myfileRes << "Sensitivity Averaged" << endl;
    return;
  }

  myfileRes.open(string("Output_Direct_Diff_") + fileSuffix + string(".txt"), ios::app);
  myfileRes.precision(15);

  myfileRes << scientific << fun << "\t";
  if (dynamic) myfileRes << scientific << funAvg << "\t";
  myfileRes << scientific << der << "\t";
  myfileRes << scientific << derAvg << endl;

  cout << "Objective function: " << fun << ". Global derivative of the " << varName << ": " << totalForwardGradient
       << "." << endl;
}

void CFEASolver::ComputeOFRefGeom(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  bool fsi = config->GetFSISimulation();
  unsigned long timeIter = config->GetTimeIter();

  su2double objectiveFunction = 0.0;
  unsigned long nSurfPoints = 0;

  SU2_OMP_PARALLEL {
    su2double objFunLocal = 0.0;
    unsigned long nSurfLocal = 0;

    if (!config->GetRefGeomSurf()) {
      SU2_OMP_FOR_STAT(omp_chunk_size)
      for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
        objFunLocal += SquaredDistance(nVar, nodes->GetReferenceGeometry(iPoint), nodes->GetSolution(iPoint));
      }
      END_SU2_OMP_FOR
    } else {
      for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
        if ((config->GetMarkerAllKindBC(iMarker) == LOAD_BOUNDARY) ||
            (config->GetMarkerAllKindBC(iMarker) == LOAD_DIR_BOUNDARY) ||
            (config->GetMarkerAllKindBC(iMarker) == FLOWLOAD_BOUNDARY)) {
          SU2_OMP_FOR_STAT(OMP_MIN_SIZE)
          for (unsigned long iVertex = 0; iVertex < geometry->GetnVertex(iMarker); ++iVertex) {
            auto iPoint = geometry->vertex[iMarker][iVertex]->GetNode();

            nSurfLocal += geometry->nodes->GetDomain(iPoint);

            if (geometry->nodes->GetDomain(iPoint))
              objFunLocal += SquaredDistance(nVar, nodes->GetReferenceGeometry(iPoint), nodes->GetSolution(iPoint));
          }
          END_SU2_OMP_FOR
        }
      }
    }
    AtomicAdd(objFunLocal, objectiveFunction);
    AtomicAdd(nSurfLocal, nSurfPoints);
  }
  END_SU2_OMP_PARALLEL
  SU2_MPI::Allreduce(&objectiveFunction, &totalOFRefGeom, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

  unsigned long nPointsOF = geometry->GetGlobalNPointDomain();
  if (config->GetRefGeomSurf()) {
    SU2_MPI::Allreduce(&nSurfPoints, &nPointsOF, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  }
  totalOFRefGeom *= config->GetRefGeomPenalty() / nPointsOF;
  totalOFRefGeom += penaltyValue;
  globalOFRefGeom += totalOFRefGeom;

  /// TODO: Temporary output files for the direct mode.

  if ((rank == MASTER_NODE) && (config->GetDirectDiff() != NO_DERIVATIVE)) {
    /*--- Forward mode AD results. ---*/

    su2double localForwardGradient = SU2_TYPE::GetDerivative(totalOFRefGeom);
    su2double objectiveFunctionAveraged = globalOFRefGeom / (timeIter + 1.0 + EPS);

    if (fsi)
      totalForwardGradient = localForwardGradient;
    else
      totalForwardGradient += localForwardGradient;

    su2double averagedGradient = totalForwardGradient / (timeIter + 1.0);

    OutputForwardModeGradient(config, false, totalOFRefGeom, objectiveFunctionAveraged, localForwardGradient,
                              averagedGradient);
  }
}

void CFEASolver::ComputeOFRefNode(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  bool fsi = config->GetFSISimulation();
  unsigned long timeIter = config->GetTimeIter();

  su2double dist[MAXNVAR] = {0.0}, distReduce[MAXNVAR];

  /*--- Convert global point index to local. ---*/
  long iPoint = geometry->GetGlobalToLocalPoint(config->GetRefNodeID());

  if (iPoint >= 0) {
    if (geometry->nodes->GetDomain(iPoint)) {
      for (unsigned short iVar = 0; iVar < nVar; ++iVar)
        dist[iVar] = nodes->GetSolution(iPoint, iVar) - config->GetRefNodeDisplacement(iVar);
    }
  }

  SU2_MPI::Allreduce(dist, distReduce, MAXNVAR, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

  totalOFRefNode = config->GetRefNodePenalty() * Norm(int(MAXNVAR), distReduce) + penaltyValue;

  globalOFRefNode += totalOFRefNode;

  /// TODO: Temporary output files for the direct mode.

  if ((rank == MASTER_NODE) && (config->GetDirectDiff() != NO_DERIVATIVE)) {
    /*--- Forward mode AD results. ---*/

    su2double localForwardGradient = SU2_TYPE::GetDerivative(totalOFRefNode);
    su2double objectiveFunctionAveraged = globalOFRefNode / (timeIter + 1.0 + EPS);

    if (fsi)
      totalForwardGradient = localForwardGradient;
    else
      totalForwardGradient += localForwardGradient;

    su2double averagedGradient = totalForwardGradient / (timeIter + 1.0);

    OutputForwardModeGradient(config, false, totalOFRefNode, objectiveFunctionAveraged, localForwardGradient,
                              averagedGradient);
  }
}

void CFEASolver::ComputeOFVolFrac(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED
  /*--- Perform a volume average of the physical density of the elements for topology optimization ---*/

  su2double totalVolume = 0.0, integral = 0.0, discreteness = 0.0;

  SU2_OMP_PARALLEL {
    su2double totVolLoc = 0.0, integralLoc = 0.0, discreteLoc = 0.0;

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (unsigned long iElem = 0; iElem < nElement; ++iElem) {
      /*--- count only elements that belong to the partition ---*/
      if (geometry->nodes->GetDomain(geometry->elem[iElem]->GetNode(0))) {
        su2double volume = geometry->elem[iElem]->GetVolume();
        su2double rho = elementProperties[iElem]->GetPhysicalDensity();
        totVolLoc += volume;
        integralLoc += volume * rho;
        discreteLoc += volume * 4.0 * rho * (1.0 - rho);
      }
    }
    END_SU2_OMP_FOR

    AtomicAdd(totVolLoc, totalVolume);
    AtomicAdd(integralLoc, integral);
    AtomicAdd(discreteLoc, discreteness);
  }
  END_SU2_OMP_PARALLEL

  su2double tmp;
  SU2_MPI::Allreduce(&totalVolume, &tmp, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  totalVolume = tmp;
  SU2_MPI::Allreduce(&integral, &tmp, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  integral = tmp;
  SU2_MPI::Allreduce(&discreteness, &tmp, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  discreteness = tmp;

  totalOFDiscreteness = discreteness / totalVolume;
  totalOFVolFrac = integral / totalVolume;
}

void CFEASolver::ComputeOFCompliance(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED
  /*--- If the loads are being applied incrementaly ---*/
  const bool incrementalLoad = config->GetIncrementalLoad();

  /*--- Computation (compliance = sum(f dot u) ) ---*/
  /*--- Cannot be computed as u^T K u as the problem may not be linear ---*/

  su2double compliance = 0.0;

  SU2_OMP_PARALLEL {
    su2double compLocal = 0.0;

    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (unsigned long iPoint = 0; iPoint < nPointDomain; iPoint++) {
      unsigned short iVar;
      su2double nodalForce[MAXNVAR];

      /*--- Initialize with loads speficied through config ---*/
      for (iVar = 0; iVar < nVar; iVar++) nodalForce[iVar] = nodes->GetSurfaceLoadRes(iPoint, iVar);

      /*--- Add contributions due to body forces ---*/
      if (bodyForces)
        for (iVar = 0; iVar < nVar; iVar++) nodalForce[iVar] += nodes->GetBodyForcesRes(iPoint, iVar);

      /*--- Add contributions due to fluid loads---*/
      for (iVar = 0; iVar < nVar; iVar++) nodalForce[iVar] += nodes->GetFlowTraction(iPoint, iVar);

      /*--- Correct for incremental loading ---*/
      if (incrementalLoad)
        for (iVar = 0; iVar < nVar; iVar++) nodalForce[iVar] *= loadIncrement;

      /*--- Add work contribution from this node ---*/
      for (iVar = 0; iVar < nVar; iVar++) compLocal += nodalForce[iVar] * nodes->GetSolution(iPoint, iVar);
    }
    END_SU2_OMP_FOR

    AtomicAdd(compLocal, compliance);
  }
  END_SU2_OMP_PARALLEL

  SU2_MPI::Allreduce(&compliance, &totalOFCompliance, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
}

void CFEASolver::StiffnessPenalty(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED

  if (config->GetTotalDVPenalty() == 0.0) {
    /*--- No need to go into expensive computations. ---*/
    penaltyValue = 0.0;
    return;
  }
  const su2double tRef = config->GetTemperatureRef();

  su2double weightedValue = 0.0;
  su2double weightedValueReduce = 0.0;
  su2double totalVolume = 0.0;
  su2double totalVolumeReduce = 0.0;

  /*--- Loop over the elements in the domain. ---*/
  SU2_OMP_PARALLEL {
    su2double weightedLoc = 0.0, totalVolLoc = 0.0;

    SU2_OMP_FOR_DYN(omp_chunk_size)
    for (unsigned long iElem = 0; iElem < nElement; iElem++) {
      int thread = omp_get_thread_num();

      int elKind;
      unsigned short iNode, nNodes, iDim;
      unsigned long indexNode[MAXNNODE_3D];

      GetElemKindAndNumNodes(geometry->elem[iElem]->GetVTKType(), elKind, nNodes);

      CElement* element = elementContainer[FEA_TERM][elKind + thread * MAX_FE_KINDS];

      /*--- For the number of nodes, we get the coordinates from the connectivity matrix ---*/
      for (iNode = 0; iNode < nNodes; iNode++) {
        indexNode[iNode] = geometry->elem[iElem]->GetNode(iNode);
        for (iDim = 0; iDim < nDim; iDim++) {
          su2double valCoord = GetValCoord(geometry, indexNode[iNode], iDim);
          element->SetRefCoord(iNode, iDim, valCoord);
        }
        if (heatNodes) {
          element->SetTemperature(iNode, heatNodes->GetSolution(indexNode[iNode], 0) * tRef);
        }
      }

      // Avoid double-counting elements:
      // Only add the value if the first node is in the domain
      if (geometry->nodes->GetDomain(indexNode[0])) {
        // Compute the area/volume of the element
        su2double elementVolume;

        if (nDim == 2)
          elementVolume = element->ComputeArea();
        else
          elementVolume = element->ComputeVolume();

        // Compute the total volume
        totalVolLoc += elementVolume;

        // Retrieve the value of the design variable
        su2double dvValue = numericsContainer.Get(FEA_TERM)->GetDVVal(elementProperties[iElem]->GetDV());

        // Add the weighted sum of the value of the design variable
        weightedLoc += dvValue * elementVolume;
      }
    }
    END_SU2_OMP_FOR

    AtomicAdd(totalVolLoc, totalVolume);
    AtomicAdd(weightedLoc, weightedValue);
  }
  END_SU2_OMP_PARALLEL

  // Reduce value across processors for parallelization

  SU2_MPI::Allreduce(&weightedValue, &weightedValueReduce, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&totalVolume, &totalVolumeReduce, 1, MPI_DOUBLE, MPI_SUM, SU2_MPI::GetComm());

  su2double ratio = 1.0 - weightedValueReduce / totalVolumeReduce;

  penaltyValue = config->GetTotalDVPenalty() * ratio * ratio;
}

void CFEASolver::LoadRestart(CGeometry** geometry, CSolver*** solver, CConfig* config, int iter, bool updateGeo) {
  SU2_ZONE_SCOPED

  const bool dynamic = config->GetTimeDomain();
  const bool fluidStructure = config->GetFSISimulation();
  const bool discreteAdjoint = config->GetDiscreteAdjoint();

  /*--- Skip coordinates ---*/

  const auto skipVars = geometry[MESH_0]->GetnDim();

  /*--- Read the restart data from either an ASCII or binary SU2 file. ---*/

  string filename = config->GetSolutionFileName();

  if (config->GetReadBinaryRestart()) {
    filename = config->GetFilename(filename, ".dat", iter);
    ReadSU2RestartBinary(geometry[MESH_0], config, filename);
  } else {
    filename = config->GetFilename(filename, ".csv", iter);
    ReadSU2RestartASCII(geometry[MESH_0], config, filename);
  }

  /*--- Load data from the restart into correct containers. ---*/

  unsigned long iPointGlobal, counter = 0;

  for (iPointGlobal = 0; iPointGlobal < geometry[MESH_0]->GetGlobalNPointDomain(); iPointGlobal++) {
    /*--- Retrieve local index. If this node from the restart file lives
     on the current processor, we will load and instantiate the vars. ---*/

    auto iPointLocal = geometry[MESH_0]->GetGlobalToLocalPoint(iPointGlobal);

    if (iPointLocal >= 0) {
      /*--- We need to store this point's data, so jump to the correct
       offset in the buffer of data from the restart file and load it. ---*/

      const auto index = counter * restartVars[1] + skipVars;
      const passivedouble* sol = &restartData[index];

      for (unsigned short iVar = 0; iVar < nVar; iVar++) {
        nodes->SetSolution(iPointLocal, iVar, sol[iVar]);
        if (dynamic) {
          nodes->SetSolutionVel(iPointLocal, iVar, sol[iVar + nVar]);
          nodes->SetSolutionAccel(iPointLocal, iVar, sol[iVar + 2 * nVar]);
        }
        if (fluidStructure && discreteAdjoint) {
          nodes->SetSolutionOld(iPointLocal, iVar, sol[iVar]);
        }
      }

      /*--- Increment the overall counter for how many points have been loaded. ---*/
      counter++;
    }
  }

  /*--- Detect a wrong solution file. ---*/

  if (counter != nPointDomain) {
    SU2_MPI::Error("The solution file " + filename +
                       " doesn't match with the mesh file!\n"
                       "It could be empty lines at the end of the file.",
                   CURRENT_FUNCTION);
  }

  /*--- MPI. If dynamic, we also need to communicate the old solution. ---*/

  InitiateComms(geometry[MESH_0], config, MpiQuantities::SOLUTION_FEA);
  CompleteComms(geometry[MESH_0], config, MpiQuantities::SOLUTION_FEA);

  /*--- It's important to not push back the solution when this function is used to load solutions for
   * unsteady discrete adjoints, otherwise we overwrite one of the two solutions needed. ---*/
  if (dynamic && updateGeo) nodes->SetSolutionTimeN();

  if (fluidStructure) {
    for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) {
      nodes->SetSolutionPred(iPoint, nodes->GetSolution(iPoint));
      nodes->SetSolutionPredOld(iPoint, nodes->GetSolution(iPoint));
    }

    if (dynamic) {
      for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint)
        nodes->SetSolutionVelPred(iPoint, nodes->GetSolutionVel(iPoint));
    }

    if (discreteAdjoint) {
      for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) nodes->SetSolutionOld(iPoint, nodes->GetSolution(iPoint));
    }
  }

  /*--- Delete the class memory that is used to load the restart. ---*/

  restartVars = decltype(restartVars){};
  restartData = decltype(restartData){};
}

void CFEASolver::RegisterVariables(CGeometry* geometry, CConfig* config, bool reset) {
  SU2_ZONE_SCOPED
  /*--- Register the element density to get the derivatives required for
  material-based topology optimization, this is done here because element_properties
  is a member of CFEASolver only. ---*/
  if (!config->GetTopologyOptimization()) return;

  for (unsigned long iElem = 0; iElem < geometry->GetnElem(); iElem++) elementProperties[iElem]->RegisterDensity();
}

void CFEASolver::ExtractAdjointVariables(CGeometry* geometry, CConfig* config) {
  SU2_ZONE_SCOPED
  /*--- Extract and output derivatives for topology optimization, this is done
  here because element_properties is a member of CFEASolver only and the output
  structure only supports nodal values (these are elemental). ---*/
  if (!config->GetTopologyOptimization()) return;

  unsigned long iElem, nElem = geometry->GetnElem(), nElemDomain = geometry->GetGlobalNElemDomain();

  /*--- Allocate and initialize an array onto which the derivatives of every partition
  will be reduced, this is to output results in the correct order, it is not a very
  memory efficient solution... single precision is enough for output. ---*/
  float *sendBuf = new float[nElemDomain], *recBuf = nullptr;
  for (iElem = 0; iElem < nElemDomain; ++iElem) sendBuf[iElem] = 0.0;

  for (iElem = 0; iElem < nElem; ++iElem) {
    unsigned long iElemGlobal = geometry->elem[iElem]->GetGlobalIndex();
    sendBuf[iElemGlobal] = SU2_TYPE::GetValue(elementProperties[iElem]->GetAdjointDensity());
  }

#ifdef HAVE_MPI
  if (rank == MASTER_NODE) recBuf = new float[nElemDomain];
  /*--- Need to use this version of Reduce instead of the wrapped one because we use float ---*/
  MPI_Reduce(sendBuf, recBuf, nElemDomain, MPI_FLOAT, MPI_SUM, MASTER_NODE, SU2_MPI::GetComm());
#else
  recBuf = sendBuf;
#endif

  /*--- The master writes the file ---*/
  if (rank == MASTER_NODE) {
    string filename = config->GetTopologyOptimFileName();
    ofstream file;
    file.open(filename);
    for (iElem = 0; iElem < nElemDomain; ++iElem) file << recBuf[iElem] << "\n";
  }

  delete[] sendBuf;
#ifdef HAVE_MPI
  if (rank == MASTER_NODE) delete[] recBuf;
#endif
}

void CFEASolver::SetNumericsInputs(const CSolver* adjSolver, const CConfig* config) {
  /*--- Some numerics are only instanciated under these conditions ---*/
  const bool nonlinear = config->GetGeometricConditions() == StructDeformation::LARGE;
  const bool deEffects = config->GetDEEffects() && nonlinear;
  const bool elementBased = IsElementBased() && nonlinear;

  auto* feaNumerics = numericsContainer.Get(FEA_TERM);
  auto* deNumerics = numericsContainer.Get(DE_TERM);
  auto* nhcompNumerics = numericsContainer.Get(MAT_NHCOMP);
  auto* idealdeNumerics = numericsContainer.Get(MAT_IDEALDE);
  auto* knowlesNumerics = numericsContainer.Get(MAT_KNOWLES);

  for (unsigned short iProp = 0; iProp < config->GetnElasticityMat(); iProp++) {
    su2double e = adjSolver->GetValYoung(iProp);
    su2double nu = adjSolver->GetValPoisson(iProp);
    su2double rho = adjSolver->GetValRho(iProp);
    su2double rhoDL = adjSolver->GetValRhoDL(iProp);

    /*--- Add dependencies for E and Nu ---*/

    feaNumerics->SetMaterialProperties(iProp, e, nu);

    /*--- Add dependencies for Rho and Rho_DL ---*/

    feaNumerics->SetMaterialDensity(iProp, rho, rhoDL);

    /*--- Add dependencies for element-based simulations. ---*/

    if (elementBased) {
      /*--- Neo Hookean Compressible ---*/
      nhcompNumerics->SetMaterialProperties(iProp, e, nu);
      nhcompNumerics->SetMaterialDensity(iProp, rho, rhoDL);

      /*--- Ideal DE ---*/
      idealdeNumerics->SetMaterialProperties(iProp, e, nu);
      idealdeNumerics->SetMaterialDensity(iProp, rho, rhoDL);

      /*--- Knowles ---*/
      knowlesNumerics->SetMaterialProperties(iProp, e, nu);
      knowlesNumerics->SetMaterialDensity(iProp, rho, rhoDL);
    }
  }

  if (deEffects) {
    for (unsigned short iEField = 0; iEField < adjSolver->GetnEField(); iEField++) {
      feaNumerics->SetElectricField(iEField, adjSolver->GetValEField(iEField));
      deNumerics->SetElectricField(iEField, adjSolver->GetValEField(iEField));
    }
  }

  /*--- Add dependencies for element-based simulations. ---*/

  switch (config->GetDVFEA()) {
    case YOUNG_MODULUS:
    case POISSON_RATIO:
    case DENSITY_VAL:
    case DEAD_WEIGHT:
    case ELECTRIC_FIELD:

      for (unsigned short iDV = 0; iDV < adjSolver->GetnDVFEA(); iDV++) {
        su2double dvfea = adjSolver->GetValDVFEA(iDV);

        feaNumerics->SetDVVal(iDV, dvfea);

        if (deEffects) deNumerics->SetDVVal(iDV, dvfea);

        if (elementBased) {
          nhcompNumerics->SetDVVal(iDV, dvfea);
          idealdeNumerics->SetDVVal(iDV, dvfea);
          knowlesNumerics->SetDVVal(iDV, dvfea);
        }
      }
      break;
  }
}

void CFEASolver::FilterElementDensities(CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED
  /*--- Apply a filter to the design densities of the elements to generate the
  physical densities which are the ones used to penalize their stiffness. ---*/

  EnumProjectionFunction type;
  unsigned short searchLim;
  su2double param, radius;

  vector<pair<EnumFilterKernel, su2double> > kernels;
  vector<su2double> filterRadius;
  for (unsigned short iKernel = 0; iKernel < config->GetTopologyOptimNumKernels(); ++iKernel) {
    EnumFilterKernel type;
    config->GetTopologyOptimKernel(iKernel, type, param, radius);
    kernels.emplace_back(type, param);
    filterRadius.push_back(radius);
  }
  searchLim = config->GetTopologySearchLimit();
  config->GetTopologyOptimProjection(type, param);

  auto* physicalRho = new su2double[nElement];

  /*--- "Rectify" the input, initialize the physical density with
  the design density (the filter function works in-place). ---*/
  SU2_OMP_PARALLEL_(for schedule(static,omp_chunk_size))
  for (auto iElem = 0ul; iElem < nElement; ++iElem) {
    su2double rho = elementProperties[iElem]->GetDesignDensity();
    if (rho > 1.0)
      physicalRho[iElem] = 1.0;
    else if (rho < 0.0)
      physicalRho[iElem] = 0.0;
    else
      physicalRho[iElem] = rho;
  }
  END_SU2_OMP_PARALLEL

  geometry->FilterValuesAtElementCG(filterRadius, kernels, searchLim, physicalRho);

  SU2_OMP_PARALLEL {
    /*--- Apply projection. ---*/
    switch (type) {
      case EnumProjectionFunction::NONE:
        break;
      case EnumProjectionFunction::HEAVISIDE_UP:
        SU2_OMP_FOR_STAT(omp_chunk_size)
        for (auto iElem = 0ul; iElem < nElement; ++iElem)
          physicalRho[iElem] = 1.0 - exp(-param * physicalRho[iElem]) + physicalRho[iElem] * exp(-param);
        END_SU2_OMP_FOR
        break;
      case EnumProjectionFunction::HEAVISIDE_DOWN:
        SU2_OMP_FOR_STAT(omp_chunk_size)
        for (auto iElem = 0ul; iElem < nElement; ++iElem)
          physicalRho[iElem] = exp(-param * (1.0 - physicalRho[iElem])) - (1.0 - physicalRho[iElem]) * exp(-param);
        END_SU2_OMP_FOR
        break;
      default:
        SU2_OMP_MASTER
        SU2_MPI::Error("Unknown type of projection function", CURRENT_FUNCTION);
        END_SU2_OMP_MASTER
    }

    /*--- If input was out of bounds use the bound instead of the filtered
     value, useful to enforce solid or void regions (e.g. a skin). ---*/
    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iElem = 0ul; iElem < nElement; ++iElem) {
      su2double rho = elementProperties[iElem]->GetDesignDensity();
      if (rho > 1.0)
        elementProperties[iElem]->SetPhysicalDensity(1.0);
      else if (rho < 0.0)
        elementProperties[iElem]->SetPhysicalDensity(0.0);
      else
        elementProperties[iElem]->SetPhysicalDensity(physicalRho[iElem]);
    }
    END_SU2_OMP_FOR

    /*--- Compute nodal averages for output. ---*/
    SU2_OMP_FOR_STAT(omp_chunk_size)
    for (auto iPoint = 0ul; iPoint < nPoint; ++iPoint) {
      su2double sum = 0, vol = 0;
      for (auto iElem : geometry->nodes->GetElems(iPoint)) {
        su2double w = geometry->nodes->GetVolume(iPoint);
        sum += w * elementProperties[iElem]->GetPhysicalDensity();
        vol += w;
      }
      nodes->SetAuxVar(iPoint, 0, sum / vol);
    }
    END_SU2_OMP_FOR
  }
  END_SU2_OMP_PARALLEL

  delete[] physicalRho;

  /*--- For when this method is called directly, e.g. by the adjoint solver. ---*/
  topolFilterApplied = true;
}
