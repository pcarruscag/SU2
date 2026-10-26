/*!
 * \file CDriverBase.hpp
 * \brief Base class template for all drivers.
 * \author H. Patel, A. Gastaldi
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
 * modify it under the terms of the GNU Lesser/ General Public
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

#include "../../include/drivers/CDriverBase.hpp"

#include "../../../Common/include/geometry/CPhysicalGeometry.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../include/variables/CPrimitiveIndices.hpp"

using namespace std;

CDriverBase::CDriverBase(char* confFile, unsigned short valNZone, SU2_Comm mpiCommunicator)
    : configFileName(confFile), startTime(0.0), stopTime(0.0), usedTime(0.0), timeIter(0), nZone(valNZone) {
  /*--- Some initializations are placed here so that they are also seen by the python wrapper. Note that the python
   * wrapper instantiates a driver directly. ---*/

  /*--- MPI is required to be initialized already, e.g, via SU2_MPI::Init, SU2_MPI::Init_thread, or via mpi4py in the
   * python wrapper. ---*/

  /*--- Initialize MeDiPack ---*/
#ifdef HAVE_MPI
#if defined(CODI_REVERSE_TYPE) || defined(CODI_FORWARD_TYPE)
  SU2_MPI::InitAMPI();
#endif
#endif

  /*--- Set up MPI ---*/
  SU2_MPI::SetComm(mpiCommunicator);

  rank = SU2_MPI::GetRank();
  size = SU2_MPI::GetSize();

  /*--- OpenMP initialization ---*/
  omp_initialize();

  /*--- Initialize AD ---*/
  AD::Initialize();
}

CDriverBase::~CDriverBase() = default;

void CDriverBase::InitializeContainers() {
  /*--- Create pointers to all the classes that may be used by drivers. In general, the pointers are instantiated
   * down a hierarchy over all zones, multi-grid levels, equation sets, and equation terms as described in the comments
   * below. ---*/

  configContainer = new CConfig*[nZone]();
  outputContainer = new COutput*[nZone]();
  geometryContainer = new CGeometry***[nZone]();
  solverContainer = new CSolver****[nZone]();
  numericsContainer = new CNumerics*****[nZone]();
  surfaceMovement = new CSurfaceMovement*[nZone]();
  gridMovement = new CVolumetricMovement**[nZone]();

  nInst = new unsigned short[nZone];

  for (iZone = 0; iZone < nZone; iZone++) {
    nInst[iZone] = 1;
  }
}

void CDriverBase::CommonFinalize() {
  SU2_ZONE_SCOPED

  if (numericsContainer != nullptr) {
    for (iZone = 0; iZone < nZone; iZone++) {
      delete[] numericsContainer[iZone];
    }
    delete[] numericsContainer;
  }
  if (rank == MASTER_NODE) cout << "Deleted CNumerics container." << endl;

  if (solverContainer != nullptr) {
    for (iZone = 0; iZone < nZone; iZone++) {
      delete[] solverContainer[iZone];
    }
    delete[] solverContainer;
  }
  if (rank == MASTER_NODE) cout << "Deleted CSolver container." << endl;

  if (geometryContainer != nullptr) {
    for (iZone = 0; iZone < nZone; iZone++) {
      if (geometryContainer[iZone] != nullptr) {
        for (iInst = 0; iInst < nInst[iZone]; iInst++) {
          delete geometryContainer[iZone][iInst][MESH_0];
          delete[] geometryContainer[iZone][iInst];
        }
        delete[] geometryContainer[iZone];
      }
    }
    delete[] geometryContainer;
  }
  if (rank == MASTER_NODE) cout << "Deleted CGeometry container." << endl;

  if (surfaceMovement != nullptr) {
    for (iZone = 0; iZone < nZone; iZone++) {
      delete surfaceMovement[iZone];
    }
    delete[] surfaceMovement;
  }
  if (rank == MASTER_NODE) cout << "Deleted CSurfaceMovement class." << endl;

  if (gridMovement != nullptr) {
    for (iZone = 0; iZone < nZone; iZone++) {
      if (gridMovement[iZone] != nullptr) {
        for (iInst = 0; iInst < nInst[iZone]; iInst++) {
          delete gridMovement[iZone][iInst];
        }
        delete[] gridMovement[iZone];
      }
    }
    delete[] gridMovement;
  }
  if (rank == MASTER_NODE) cout << "Deleted CVolumetricMovement class." << endl;

  if (configContainer != nullptr) {
    for (iZone = 0; iZone < nZone; iZone++) {
      delete configContainer[iZone];
    }
    delete[] configContainer;
  }
  delete driverConfig;
  if (rank == MASTER_NODE) cout << "Deleted CConfig container." << endl;

  if (outputContainer != nullptr) {
    for (iZone = 0; iZone < nZone; iZone++) {
      delete outputContainer[iZone];
    }
    delete[] outputContainer;
  }
  if (rank == MASTER_NODE) cout << "Deleted COutput class." << endl;

  delete[] nInst;
}

unsigned short CDriverBase::GetNumberDesignVariables() const { return mainConfig->GetnDV(); }

unsigned short CDriverBase::GetNumberFFDBoxes() const { return mainConfig->GetnFFDBox(); }

unsigned long CDriverBase::GetNumberDimensions() const { return mainGeometry->GetnDim(); }

unsigned long CDriverBase::GetNumberElements() const { return mainGeometry->GetnElem(); }

unsigned long CDriverBase::GetElementGlobalIndex(unsigned long iElem) const {
  if (iElem >= GetNumberElements()) {
    SU2_MPI::Error("Element index exceeds size.", CURRENT_FUNCTION);
  }
  return mainGeometry->elem[iElem]->GetGlobalIndex();
}

vector<unsigned long> CDriverBase::GetElementNodes(unsigned long iElem) const {
  if (iElem >= GetNumberElements()) {
    SU2_MPI::Error("Element index exceeds size.", CURRENT_FUNCTION);
  }
  const auto nNode = mainGeometry->elem[iElem]->GetnNodes();
  vector<unsigned long> values(nNode);

  for (auto iNode = 0u; iNode < nNode; iNode++) {
    values[iNode] = mainGeometry->elem[iElem]->GetNode(iNode);
  }
  return values;
}

unsigned long CDriverBase::GetNumberNodes() const { return mainGeometry->GetnPoint(); }

unsigned long CDriverBase::GetNumberHaloNodes() const {
  return mainGeometry->GetnPoint() - mainGeometry->GetnPointDomain();
}

unsigned long CDriverBase::GetNodeGlobalIndex(unsigned long iPoint) const {
  if (iPoint >= GetNumberNodes()) {
    SU2_MPI::Error("Node index exceeds mesh size.", CURRENT_FUNCTION);
  }
  return mainGeometry->nodes->GetGlobalIndex(iPoint);
}

bool CDriverBase::GetNodeDomain(unsigned long iPoint) const {
  if (iPoint >= GetNumberNodes()) {
    SU2_MPI::Error("Node index exceeds mesh size.", CURRENT_FUNCTION);
  }
  return mainGeometry->nodes->GetDomain(iPoint);
}

unsigned short CDriverBase::GetNumberMarkers() const { return mainConfig->GetnMarkerAll(); }

map<string, unsigned short> CDriverBase::GetMarkerIndices() const {
  const auto nMarker = mainConfig->GetnMarkerAll();
  map<string, unsigned short> indexMap;

  for (auto iMarker = 0u; iMarker < nMarker; iMarker++) {
    indexMap[mainConfig->GetMarkerAllTagBound(iMarker)] = iMarker;
  }
  return indexMap;
}

map<string, string> CDriverBase::GetMarkerTypes() const {
  map<string, string> typeMap;
  string type;

  for (auto iMarker = 0u; iMarker < mainConfig->GetnMarkerAll(); iMarker++) {
    auto tag = mainConfig->GetMarkerAllTagBound(iMarker);
    auto kindBC = mainConfig->GetMarkerAllKindBC(iMarker);

    switch (kindBC) {
      case EULER_WALL:
        type = "EULER_WALL";
        break;
      case FAR_FIELD:
        type = "FARFIELD";
        break;
      case ISOTHERMAL:
        type = "ISOTHERMAL";
        break;
      case HEAT_FLUX:
        type = "HEAT_FLUX";
        break;
      case HEAT_TRANSFER:
        type = "HEAT_TRANSFER";
        break;
      case INLET_FLOW:
        type = "INLET_FLOW";
        break;
      case OUTLET_FLOW:
        type = "OUTLET_FLOW";
        break;
      case SUPERSONIC_INLET:
        type = "SUPERSONIC_INLET";
        break;
      case SUPERSONIC_OUTLET:
        type = "SUPERSONIC_OUTLET";
        break;
      case RIEMANN_BOUNDARY:
        type = "RIEMANN";
        break;
      case GILES_BOUNDARY:
        type = "GILES";
        break;
      case DISPLACEMENT_BOUNDARY:
        type = "DISPLACEMENT";
        break;
      case LOAD_BOUNDARY:
        type = "LOAD";
        break;
      case PERIODIC_BOUNDARY:
        type = "PERIODIC";
        break;
      case SYMMETRY_PLANE:
        type = "SYMMETRY";
        break;
      case SEND_RECEIVE:
        type = "SEND_RECEIVE";
        break;
      default:
        type = "UNKNOWN_TYPE";
    }
    typeMap[tag] = type;
  }

  return typeMap;
}

vector<string> CDriverBase::GetMarkerTags() const {
  const auto nMarker = mainConfig->GetnMarkerAll();
  vector<string> tags(nMarker);

  for (auto iMarker = 0u; iMarker < nMarker; iMarker++) {
    tags[iMarker] = mainConfig->GetMarkerAllTagBound(iMarker);
  }
  return tags;
}

vector<string> CDriverBase::GetDeformableMarkerTags() const {
  const auto nMarker = mainConfig->GetnMarkerDeformMesh();
  vector<string> tags(nMarker);

  for (auto iMarker = 0u; iMarker < nMarker; iMarker++) {
    tags[iMarker] = mainConfig->GetMarkerDeformMeshTagBound(iMarker);
  }
  return tags;
}

vector<string> CDriverBase::GetCHTMarkerTags() const {
  vector<string> tags;
  const auto nMarker = mainConfig->GetnMarkerAll();

  // The CHT markers can be identified as the markers that are customizable with a BC type HEAT_FLUX or ISOTHERMAL.
  for (auto iMarker = 0u; iMarker < nMarker; iMarker++) {
    if ((mainConfig->GetMarkerAllKindBC(iMarker) == HEAT_FLUX ||
         mainConfig->GetMarkerAllKindBC(iMarker) == ISOTHERMAL) &&
        mainConfig->GetMarkerAllPyCustom(iMarker)) {
      tags.push_back(mainConfig->GetMarkerAllTagBound(iMarker));
    }
  }
  return tags;
}

vector<string> CDriverBase::GetInletMarkerTags() const {
  vector<string> tags;
  const auto nMarker = mainConfig->GetnMarkerAll();

  for (auto iMarker = 0u; iMarker < nMarker; iMarker++) {
    bool isCustomizable = mainConfig->GetMarkerAllPyCustom(iMarker);
    bool isInlet = (mainConfig->GetMarkerAllKindBC(iMarker) == INLET_FLOW);

    if (isCustomizable && isInlet) {
      tags.push_back(mainConfig->GetMarkerAllTagBound(iMarker));
    }
  }
  return tags;
}

unsigned long CDriverBase::GetNumberMarkerElements(unsigned short iMarker) const {
  if (iMarker >= GetNumberMarkers()) {
    SU2_MPI::Error("Marker index exceeds size.", CURRENT_FUNCTION);
  }
  return mainGeometry->GetnElemBound(iMarker);
}

unsigned long CDriverBase::GetMarkerElementGlobalIndex(unsigned short iMarker, unsigned long iElem) const {
  if (iElem >= GetNumberMarkerElements(iMarker)) {
    SU2_MPI::Error("Marker element index exceeds size.", CURRENT_FUNCTION);
  }
  return mainGeometry->bound[iMarker][iElem]->GetGlobalIndex();
}

vector<unsigned long> CDriverBase::GetMarkerElementNodes(unsigned short iMarker, unsigned long iElem) const {
  if (iElem >= GetNumberMarkerElements(iMarker)) {
    SU2_MPI::Error("Marker element index exceeds size.", CURRENT_FUNCTION);
  }
  unsigned short nNode = mainGeometry->bound[iMarker][iElem]->GetnNodes();
  vector<unsigned long> values(nNode);

  for (auto iNode = 0u; iNode < nNode; iNode++) {
    values[iNode] = mainGeometry->bound[iMarker][iElem]->GetNode(iNode);
  }
  return values;
}

unsigned long CDriverBase::GetNumberMarkerNodes(unsigned short iMarker) const {
  if (iMarker >= GetNumberMarkers()) {
    SU2_MPI::Error("Marker index exceeds size.", CURRENT_FUNCTION);
  }
  return mainGeometry->GetnVertex(iMarker);
}

unsigned long CDriverBase::GetMarkerNode(unsigned short iMarker, unsigned long iVertex) const {
  if (iVertex >= GetNumberMarkerNodes(iMarker)) {
    SU2_MPI::Error("Vertex index exceeds marker size.", CURRENT_FUNCTION);
  }
  return mainGeometry->vertex[iMarker][iVertex]->GetNode();
}

vector<passivedouble> CDriverBase::GetMarkerVertexNormals(unsigned short iMarker, unsigned long iVertex,
                                                          bool normalize) const {
  if (iVertex >= GetNumberMarkerNodes(iMarker)) {
    SU2_MPI::Error("Vertex index exceeds marker size.", CURRENT_FUNCTION);
  }
  const auto* normal = mainGeometry->vertex[iMarker][iVertex]->GetNormal();
  const su2double area = normalize ? GeometryToolbox::Norm(nDim, normal) : 1.0;

  vector<passivedouble> values(nDim, 0.0);

  for (auto iDim = 0u; iDim < nDim; iDim++) {
    values[iDim] = SU2_TYPE::GetValue(normal[iDim] / area);
  }
  return values;
}

void CDriverBase::CommunicateMeshDisplacements() {
  solverContainer[selectedZone][INST_0][MESH_0][MESH_SOL]->InitiateComms(mainGeometry, mainConfig,
                                                                         MpiQuantities::MESH_DISPLACEMENTS);
  solverContainer[selectedZone][INST_0][MESH_0][MESH_SOL]->CompleteComms(mainGeometry, mainConfig,
                                                                         MpiQuantities::MESH_DISPLACEMENTS);
}

map<string, unsigned short> CDriverBase::GetSolverIndices() const {
  map<string, unsigned short> indexMap;
  for (auto iSol = 0u; iSol < MAX_SOLS; iSol++) {
    const auto* solver = solverContainer[selectedZone][INST_0][MESH_0][iSol];
    if (solver != nullptr) {
      if (solver->GetSolverName().empty()) SU2_MPI::Error("Solver name was not defined.", CURRENT_FUNCTION);
      indexMap[solver->GetSolverName()] = iSol;
    }
  }
  return indexMap;
}

std::map<string, unsigned short> CDriverBase::GetFEASolutionIndices() const {
  if (solverContainer[selectedZone][INST_0][MESH_0][FEA_SOL] == nullptr) {
    SU2_MPI::Error("The FEA solver does not exist.", CURRENT_FUNCTION);
  }
  const auto nDim = mainGeometry->GetnDim();
  std::map<string, unsigned short> names;
  names["DISPLACEMENT_X"] = 0;
  names["DISPLACEMENT_Y"] = 1;
  if (nDim == 3) names["DISPLACEMENT_Z"] = 2;

  if (mainConfig->GetTimeDomain()) {
    names["VELOCITY_X"] = nDim;
    names["VELOCITY_Y"] = nDim + 1;
    if (nDim == 3) names["VELOCITY_Z"] = nDim + 2;
    names["ACCELERATION_X"] = 2 * nDim;
    names["ACCELERATION_Y"] = 2 * nDim + 1;
    if (nDim == 3) names["ACCELERATION_Z"] = 2 * nDim + 2;
  }
  return names;
}

map<string, unsigned short> CDriverBase::GetPrimitiveIndices() const {
  if (solverContainer[selectedZone][INST_0][MESH_0][FLOW_SOL] == nullptr) {
    SU2_MPI::Error("The flow solver does not exist.", CURRENT_FUNCTION);
  }
  return PrimitiveNameToIndexMap(
      CPrimitiveIndices<unsigned short>(mainConfig->GetKindRegime() == EnumRegime::INCOMPRESSIBLE,
                                        mainConfig->GetNEMOProblem(), nDim, mainConfig->GetnSpecies()));
}
