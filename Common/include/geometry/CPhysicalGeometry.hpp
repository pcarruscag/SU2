/*!
 * \file CPhysicalGeometry.hpp
 * \brief Headers of the physical geometry class used to read meshes from file.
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

#pragma once

#include "CGeometry.hpp"
#include "meshreader/CMeshReaderBase.hpp"
#include "../containers/C2DContainer.hpp"
#include "../toolboxes/classes_multiple_integers.hpp"
#include "../toolboxes/fem/CFaceOfElement.hpp"

/*!
 * \class CPhysicalGeometry
 * \brief Class for reading a defining the primal grid which is read from the grid file in .su2 or .cgns format.
 * \author F. Palacios, T. Economon, J. Alonso
 */
class CPhysicalGeometry final : public CGeometry {
  unordered_map<unsigned long, unsigned long> globalToLocalPoint; /*!< \brief Global-local indexation for the points. */
  long* localToGlobalPoint{nullptr};                              /*!< \brief Local-global indexation for the points. */
  unsigned long* adjCounter{nullptr};                             /*!< \brief Adjacency counter. */
  unsigned long** adjacentElem{nullptr};                          /*!< \brief Adjacency element list. */
  su2activematrix sensitivity; /*!< \brief Matrix holding the sensitivities at each point. */

  vector<vector<unsigned long> > neighbors;
  unordered_map<unsigned long, unsigned long> colorList;
  vector<string> markerTags;
  unsigned long nLocalPoint{0}, nLocalPointDomain{0}, nLocalPointGhost{0}, nLocalPointPeriodic{0}, nLocalElem{0},
      nLocalBoundElem{0}, nGlobalElem{0}, nGlobalBoundElem{0}, nLocalLine{0}, nLocalBoundTria{0}, nLocalBoundQuad{0},
      nLinearLine{0}, nLinearBoundTria{0}, nLinearBoundQuad{0}, nLocalTria{0}, nLocalQuad{0}, nLocalTetr{0},
      nLocalHexa{0}, nLocalPris{0}, nLocalPyra{0};
  unsigned long nMarkerGlobal{0};
  su2double* localCoords{nullptr};
  unsigned long* localPoints{nullptr};
  unsigned long* localColors{nullptr};
  unsigned long* connLine{nullptr};
  unsigned long* connBoundTria{nullptr};
  unsigned long* connBoundQuad{nullptr};
  unsigned long* connLineLinear{nullptr};
  unsigned long* connBoundTriaLinear{nullptr};
  unsigned long* connBoundQuadLinear{nullptr};
  unsigned long* connTria{nullptr};
  unsigned long* connQuad{nullptr};
  unsigned long* connTetr{nullptr};
  unsigned long* connHexa{nullptr};
  unsigned long* connPris{nullptr};
  unsigned long* connPyra{nullptr};
  unsigned long* idLine{nullptr};
  unsigned long* idBoundTria{nullptr};
  unsigned long* idBoundQuad{nullptr};
  unsigned long* idLineLinear{nullptr};
  unsigned long* idBoundTriaLinear{nullptr};
  unsigned long* idBoundQuadLinear{nullptr};
  unsigned long* idTria{nullptr};
  unsigned long* idQuad{nullptr};
  unsigned long* idTetr{nullptr};
  unsigned long* idHexa{nullptr};
  unsigned long* idPris{nullptr};
  unsigned long* idPyra{nullptr};
  unsigned long* elemIDLine{nullptr};
  unsigned long* elemIDBoundTria{nullptr};
  unsigned long* elemIDBoundQuad{nullptr};
  unsigned long* elemIDLineLinear{nullptr};
  unsigned long* elemIDBoundTriaLinear{nullptr};
  unsigned long* elemIDBoundQuadLinear{nullptr};

  su2double streamwisePeriodicRefNode[MAXNDIM] = {
      0}; /*!< \brief Coordinates of the reference node [m] on the receiving periodic marker, for recovered
             pressure/temperature computation only.*/

 public:
  /*--- This is to suppress Woverloaded-virtual, omitting it has no negative impact. ---*/
  using CGeometry::SetBoundControlVolume;
  using CGeometry::SetControlVolume;
  using CGeometry::SetPointConnectivity;
  using CGeometry::SetVertex;

  /*!
   * \brief Constructor of the class.
   */
  CPhysicalGeometry(void);

  /*!
   * \overload
   * \brief Reads the geometry of the grid and adjust the boundary
   *        conditions with the configuration file.
   * \param[in] config - Definition of the particular problem.
   * \param[in] val_mesh_filename - Name of the file with the grid information.
   * \param[in] val_format - Format of the file with the grid information.
   * \param[in] iZone - Domain to be read from the grid file.
   * \param[in] valNZone - Total number of domains in the grid file.
   */
  CPhysicalGeometry(CConfig* config, unsigned short iZone, unsigned short valNZone);

  /*!
   * \overload
   * \brief Accepts a geometry container holding a linearly partitioned grid
   *        with coloring performed by ParMETIS, and this routine distributes
   *        the points and cells to all partitions based on the coloring.
   * \param[in] geometry - Definition of the geometry container holding the initial linear partitions of the grid +
   * coloring. \param[in] config - Definition of the particular problem.
   */
  CPhysicalGeometry(CGeometry* geometry, CConfig* config);

  /*!
   * \overload
   * \brief Accepts a geometry container holding a linearly partitioned grid
   *        with coloring performed by ParMETIS, and this routine distributes
   *        the points and cells to all partitions based on the coloring.
   * \param[in] geometry - Definition of the geometry container holding the initial linear partitions of the grid +
   * coloring. \param[in] config - Definition of the particular problem.
   */
  CPhysicalGeometry(CGeometry* geometry, CConfig* config, bool flag);

  /*!
   * \brief Destructor of the class.
   */
  ~CPhysicalGeometry(void) override;

  /*!
   * \brief Distributes the coloring from ParMETIS so that each rank has complete information about the local grid
   * points. \param[in] geometry - Definition of the geometry container holding the initial linear partitions of the
   * grid + coloring. \param[in] config - Definition of the particular problem.
   */
  void DistributeColoring(const CConfig* config, CGeometry* geometry);

  /*!
   * \brief Distribute the grid points, including ghost points, across all ranks based on a ParMETIS coloring.
   * \param[in] config - Definition of the particular problem.
   * \param[in] geometry - Geometrical definition of the problem.
   */
  void DistributePoints(const CConfig* config, CGeometry* geometry);

  /*!
   * \brief Distribute the connectivity for a single volume element type across all ranks based on a ParMETIS coloring.
   * \param[in] config - Definition of the particular problem.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] elemType - VTK index of the element type being distributed.
   */
  void DistributeVolumeConnectivity(const CConfig* config, CGeometry* geometry, unsigned short elemType);

  /*!
   * \brief Distribute the connectivity for a single surface element type in all markers across all ranks based on a
   * ParMETIS coloring. \param[in] config - Definition of the particular problem. \param[in] geometry - Geometrical
   * definition of the problem. \param[in] elemType - VTK index of the element type being distributed.
   */
  void DistributeSurfaceConnectivity(CConfig* config, CGeometry* geometry, unsigned short elemType);

  /*!
   * \brief Broadcast the marker tags for all boundaries from the master rank to all other ranks.
   * \param[in] config - Definition of the particular problem.
   * \param[in] geometry - Geometrical definition of the problem.
   */
  void DistributeMarkerTags(CConfig* config, CGeometry* geometry);

  /*!
   * \brief Partition the marker connectivity held on the master rank according to a linear partitioning.
   * \param[in] config - Definition of the particular problem.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] elemType - VTK index of the element type being distributed.
   */
  void PartitionSurfaceConnectivity(CConfig* config, CGeometry* geometry, unsigned short elemType);

  /*!
   * \brief Load the local grid points after partitioning (owned and ghost) into the geometry class objects.
   * \param[in] config - Definition of the particular problem.
   * \param[in] geometry - Geometrical definition of the problem.
   */
  void LoadPoints(CConfig* config, CGeometry* geometry);

  /*!
   * \brief Load the local volume elements after partitioning (owned and ghost) into the geometry class objects.
   * \param[in] config - Definition of the particular problem.
   * \param[in] geometry - Geometrical definition of the problem.
   */
  void LoadVolumeElements(CConfig* config, CGeometry* geometry);

  /*!
   * \brief Load the local surface elements after partitioning (owned and ghost) into the geometry class objects.
   * \param[in] config - Definition of the particular problem.
   * \param[in] geometry - Geometrical definition of the problem.
   */
  void LoadSurfaceElements(CConfig* config, CGeometry* geometry);

  /*!
   * \brief Routine to launch non-blocking sends and recvs amongst all processors.
   * \param[in] bufSend - Buffer of data to be sent.
   * \param[in] nElemSend - Array containing the number of elements to send to other processors in cumulative storage
   * format.
   * \param[in] sendReq - Array of MPI send requests.
   * \param[in] bufRecv - Buffer of data to be received.
   * \param[in] nElemSend - Array containing the number of elements to receive from other processors in cumulative
   * storage format.
   * \param[in] sendReq - Array of MPI recv requests.
   * \param[in] countPerElem - Pieces of data per element communicated.
   */
  void InitiateCommsAll(void* bufSend, const int* nElemSend, SU2_MPI::Request* sendReq, void* bufRecv,
                        const int* nElemRecv, SU2_MPI::Request* recvReq, unsigned short countPerElem,
                        CommType commType);

  /*!
   * \brief Routine to complete the set of non-blocking communications launched with InitiateComms() with MPI_Waitany().
   * \param[in] nSends - Number of sends to be completed.
   * \param[in] sendReq - Array of MPI send requests.
   * \param[in] nRecvs - Number of receives to be completed.
   * \param[in] sendReq - Array of MPI recv requests.
   */
  void CompleteCommsAll(int nSends, SU2_MPI::Request* sendReq, int nRecvs, SU2_MPI::Request* recvReq);

  /*!
   * \brief Routine to compute the initial linear partitioning offset counts and store in persistent data structures.
   * \param[in] npointGlobal - total number of grid points in the mesh.
   */
  void PrepareOffsets(unsigned long npointGlobal);

  /*!
   * \brief Get the processor that owns the global numbering index based on the linear partitioning.
   * \param[in] globalIndex - Global index for a point.
   * \return Rank of the owner processor for the current point based on linear partitioning.
   */
  unsigned long GetLinearPartition(unsigned long globalIndex);

  /*!
   * \brief Routine to sort the adjacency for ParMETIS for graph partitioning in parallel.
   * \param[in] config - Definition of the particular problem.
   */
  void SortAdjacency(const CConfig* config);

  /*!
   * \brief Set the send receive boundaries of the grid.
   * \param[in] config - Definition of the particular problem.
   */
  void SetSendReceive(const CConfig* config) override;

  /*!
   * \brief Set the send receive boundaries of the grid.
   * \param[in] config - Definition of the particular problem.
   */
  void SetBoundaries(CConfig* config) override;

  /*!
   * \brief Set the local index that correspond with the global numbering index.
   */
  void SetGlobalToLocalPoint() override;

  /*!
   * \brief Get the local index that correspond with the global numbering index.
   * \param[in] ipoint - Global point.
   * \return Local index that correspond with the global index, -1 if not found on the current rank (process).
   */
  inline long GetGlobalToLocalPoint(unsigned long ipoint) const override {
    auto it = globalToLocalPoint.find(ipoint);
    if (it != globalToLocalPoint.cend()) return it->second;
    return -1;
  }

  /*!
   * \brief Reads the geometry of the grid and adjust the boundary
   *        conditions with the configuration file in parallel (for parmetis).
   * \param[in] config - Definition of the particular problem.
   * \param[in] meshFilename - Name of the file with the grid information.
   * \param[in] val_format - Format of the file with the grid information.
   * \param[in] iZone - Domain to be read from the grid file.
   * \param[in] valNZone - Total number of domains in the grid file.
   */
  void ReadMesh(CConfig* config, const string& meshFilename, unsigned short iZone, unsigned short valNZone);

  /*!
   * \brief Routine to load the CGNS grid points from a single zone into the proper SU2 data structures.
   * \param[in] config - definition of the particular problem.
   * \param[in] mesh   - mesh reader object containing the current zone data.
   */
  void LoadLinearlyPartitionedPoints(CConfig* config, CMeshReaderBase* mesh);

  /*!
   * \brief Routine to load the grid points from a single zone into the proper SU2 data structures for the FEM solver.
   * \param[in] config - definition of the particular problem.
   * \param[in] mesh   - mesh reader object containing the current zone data.
   */
  void LoadLinearlyPartitionedPointsFEM(CConfig* config, CMeshReaderBase* mesh);

  /*!
   * \brief Loads the interior volume elements from the mesh reader object into the primal element data structures.
   * \param[in] config - definition of the particular problem.
   * \param[in] mesh   - mesh reader object containing the current zone data.
   */
  void LoadLinearlyPartitionedVolumeElements(CConfig* config, CMeshReaderBase* mesh);

  /*!
   * \brief Loads the interior volume elements from the mesh reader object into the primal element data structures for
   * the FEM solver. \param[in] config - definition of the particular problem. \param[in] mesh   - mesh reader object
   * containing the current zone data.
   */
  void LoadLinearlyPartitionedVolumeElementsFEM(CConfig* config, CMeshReaderBase* mesh);

  /*!
   * \brief Loads the boundary elements (markers) from the mesh reader object into the primal element data structures.
   * \param[in] config - definition of the particular problem.
   * \param[in] mesh   - mesh reader object containing the current zone data.
   */
  void LoadUnpartitionedSurfaceElements(CConfig* config, CMeshReaderBase* mesh);

  /*!
   * \brief Loads the boundary elements (markers) from the mesh reader object into the primal element data structures
   * for the FEM solver. \param[in] config - definition of the particular problem. \param[in] mesh   - mesh reader
   * object containing the current zone data.
   */
  void LoadLinearlyPartitionedSurfaceElementsFEM(CConfig* config, CMeshReaderBase* mesh);

  /*!
   * \brief Prepares the grid point adjacency based on a linearly partitioned mesh object needed by ParMETIS for graph
   * partitioning in parallel. \param[in] config - Definition of the particular problem.
   */
  void PrepareAdjacency(const CConfig* config);

  /*!
   * \brief Find repeated nodes between two elements to identify the common face.
   * \param[in] firstElem - Identification of the first element.
   * \param[in] secondElem - Identification of the second element.
   * \param[in] faceFirstElem - Index of the common face for the first element.
   * \param[in] faceSecondElem - Index of the common face for the second element.
   * \return It provides 0 or 1 depending if there is a common face or not.
   */
  bool FindFace(unsigned long firstElem, unsigned long secondElem, unsigned short& faceFirstElem,
                unsigned short& faceSecondElem) override;

  /*!
   * \brief Compute surface area (positive z-direction) for force coefficient non-dimensionalization.
   * \param[in] config - Definition of the particular problem.
   */
  void SetPositiveZArea(CConfig* config) override;

  /*!
   * \brief Set points which surround a point.
   */
  void SetPointConnectivity() override;

  /*!
   * \brief Set a renumbering using a Reverse Cuthill-McKee Algorithm
   * \param[in] config - Definition of the particular problem.
   */
  void SetRCMOrdering(CConfig* config) override;

  /*!
   * \brief Set elements which surround an element.
   */
  void SetElementConnectivity(void) override;

  /*!
   * \brief Set the volume element associated to each boundary element.
   */
  void SetBoundVolume(void) override;

  /*!
   * \brief Set boundary vertex.
   * \param[in] config - Definition of the particular problem.
   */
  void SetVertex(const CConfig* config) override;

  /*!
   * \brief Set number of span wise level for turbomachinery computation.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeNSpan(CConfig* config, unsigned short iZone, unsigned short markerFlag, bool allocate) override;

  /*!
   * \brief Set turbo boundary vertex.
   * \param[in] config - Definition of the particular problem.
   */
  void SetTurboVertex(CConfig* config, unsigned short iZone, unsigned short markerFlag, bool allocate) override;

  /*!
   * \brief update turbo boundary vertex.
   * \param[in] config - Definition of the particular problem.
   */
  void UpdateTurboVertex(CConfig* config, unsigned short iZone, unsigned short markerFlag) override;

  /*!
   * \brief Set turbo boundary vertex.
   * \param[in] config - Definition of the particular problem.
   */
  void SetAvgTurboValue(CConfig* config, unsigned short iZone, unsigned short markerFlag, bool allocate) override;

  /*!
   * \brief Set turbo boundary vertex.
   * \param[in] config - Definition of the particular problem.
   */
  void GatherInOutAverageValues(CConfig* config, bool allocate) override;

  /*!
   * \brief Store all the turboperformance in the solver in ZONE_0.
   * \param[in] donorGeometry  - Solution from the donor mesh.
   * \param[in] target_geometry - Solution from the target mesh.
   * \param[in] donorZone       - counter of the donor solution
   */
  void SetAvgTurboGeoValues(const CConfig* donorConfig, CGeometry* donorGeometry, unsigned short donorZone) override;

  /*!
   * \brief Set the edge structure of the control volume.
   * \param[in] config - Definition of the particular problem.
   * \param[in] action - Allocate or not the new elements.
   */
  void SetControlVolume(CConfig* config, unsigned short action) override;

  /*!
   * \brief Visualize the structure of the control volume(s).
   * \param[in] config - Definition of the particular problem.
   */
  void VisualizeControlVolume(const CConfig* config) const override;

  /*!
   * \brief Mach the near field boundary condition.
   * \param[in] config - Definition of the particular problem.
   */
  void MatchActuatorDisk(const CConfig* config) override;

  /*!
   * \brief Set boundary vertex structure of the control volume.
   * \param[in] config - Definition of the particular problem.
   * \param[in] action - Allocate or not the new elements.
   */
  void SetBoundControlVolume(const CConfig* config, unsigned short action) override;

  /*!
   * \brief Set the maximum cell-center to cell-center distance for CVs.
   * \param[in] config - Definition of the particular problem.
   */
  void SetMaxLength(CConfig* config) override;

  /*!
   * \brief Set the Tecplot file.
   * \param[in] configFilename - Name of the file where the Tecplot
   *            information is going to be stored.
   * \param[in] newFile - Create a new file.
   */
  void SetTecPlot(char configFilename[MAX_STRING_SIZE], bool newFile) override;

  /*!
   * \brief Set the output file for boundaries in Tecplot
   * \param[in] config - Definition of the particular problem.
   * \param[in] meshFilename - Name of the file where the Tecplot
   *            information is going to be stored.
   * \param[in] newFile - Create a new file.
   */
  void SetBoundTecPlot(char meshFilename[MAX_STRING_SIZE], bool newFile, CConfig* config) override;

  /*!
   * \brief Check the volume element orientation.
   * \param[in] config - Definition of the particular problem.
   */
  void CheckIntElemOrientation(const CConfig* config) override;

  /*!
   * \brief Check the volume element orientation.
   * \param[in] config - Definition of the particular problem.
   */
  void CheckBoundElemOrientation(const CConfig* config) override;

  /*!
   * \brief Set the domains for grid grid partitioning using ParMETIS.
   * \param[in] config - Definition of the particular problem.
   */
  void SetColorGridParallel(const CConfig* config) override;

  /*!
   * \brief Set the domains for FEM grid partitioning using ParMETIS.
   * \param[in] config - Definition of the particular problem.
   */
  void SetColorFEMGridParallel(CConfig* config) override;

  /*!
   * \brief Determine the donor elements for the boundary elements on viscous
            wall boundaries when wall functions are used.
   * \param[in]  config - Definition of the particular problem.
   */
  void DetermineDonorElementsWallFunctions(CConfig* config);

#ifdef HAVE_MPI
#ifdef HAVE_PARMETIS
  /*!
   * \brief Function, which converts the input the format for ParMETIS and calls
   *        ParMETIS to determine the actual colors of the elements.
   * \param[in] adjacency - Adjacency information of the elements.
   * \param[in] vwgt      - Weights of the vertices of the graph, which are the elements.
   * \param[in] adjwgt    - Weights of the adjacencies of the graph.
   */
  void DetermineFEMColorsViaParMETIS(vector<vector<unsigned long> >& adjacency, vector<passivedouble>& vwgt,
                                     vector<vector<passivedouble> >& adjwgt);
#endif
#endif

  /*!
   * \brief Determine whether or not the Jacobians of the elements and faces
            are constant and a length scale of the elements.
   * \param[in]  config - Definition of the particular problem.
   */
  void DetermineFEMConstantJacobiansAndLenScale(CConfig* config);

  /*!
   * \brief Compute the weights of the FEM graph for ParMETIS.
   * \param[in]  config                       - Definition of the particular problem.
   * \param[in]  localFaces                   - Vector, which contains the element faces of this rank.
   * \param[in]  adjacency                    - Neighbors of the element.
   * \param[in]  mapExternalElemIDToTimeLevel - Map from the external element ID's to their time level
                                                and number of DOFs.
   * \param[out] vwgt                         - Weights of the vertices of the graph, i.e. the elements.
   * \param[out] adjwgt                       - Weights of the edges of the graph.
   */
  void DetermineFEMGraphWeights(CConfig* config, const vector<CFaceOfElement>& localFaces,
                                const vector<vector<unsigned long> >& adjacency,
                                const map<unsigned long, CUnsignedShort2T>& mapExternalElemIDToTimeLevel,
                                vector<passivedouble>& vwgt, vector<vector<passivedouble> >& adjwgt);

  /*!
   * \brief Function, which determines the adjacency information of the graph
   *        representation of the grid.
   * \param[in]  localFaces - Vector containing the local matching faces of the FEM grid.
   * \param[out] adjacency  - Vector of vectors to store the adjacency.
   */
  void DetermineGraphAdjacency(const vector<CFaceOfElement>& localFaces, vector<vector<unsigned long> >& adjacency);

  /*!
   * \brief Function, which determines the matching faces of a FEM grid.
   * \param[in]  config      - Definition of the particular problem.
   * \param[out] localFaces  - Vector containing the local faces of the FEM grid.
   *                           On output the matching faces are stored as one face.
   */
  void DetermineMatchingFacesFEMGrid(const CConfig* config, vector<CFaceOfElement>& localFaces);

  /*!
   * \brief Function, which determines the non-matching faces of a FEM grid.
   * \param[in]  config                - Definition of the particular problem.
   * \param[in,out] localMatchingFaces - Vector containing the local faces of the FEM grid.
   *                                     On output the non-matching faces are removed.
   */
  void DetermineNonMatchingFacesFEMGrid(const CConfig* config, vector<CFaceOfElement>& localMatchingFaces);

  /*!
   * \brief Function, which determines the owner of the internal faces, i.e. which element
   *        is responsible for computing the fluxes through the face.
   * \param[in]  localFaces                   - Vector, which contains the element faces of this rank.
   * \param[out] mapExternalElemIDToTimeLevel - Map from the external element ID's to their time level and number of
   * DOFs.
   */
  void DetermineOwnershipInternalFaces(vector<CFaceOfElement>& localFaces,
                                       map<unsigned long, CUnsignedShort2T>& mapExternalElemIDToTimeLevel);

  /*!
   * \brief Determine the neighboring information for periodic faces of a FEM grid.
   * \param[in]     config      - Definition of the particular problem.
   * \param[in,out] localFaces  - Vector, which contains the element faces of this rank.
   */
  void DeterminePeriodicFacesFEMGrid(CConfig* config, vector<CFaceOfElement>& localFaces);

  /*!
   * \brief Determine the time level of the elements when time accurate local time stepping is employed.
   * \param[in]  config                       - Definition of the particular problem.
   * \param[in]  localFaces                   - Vector, which contains the element faces of this rank.
   * \param[out] mapExternalElemIDToTimeLevel - Map from the external element ID's to their time level and number of
   * DOFs.
   */
  void DetermineTimeLevelElements(CConfig* config, const vector<CFaceOfElement>& localFaces,
                                  map<unsigned long, CUnsignedShort2T>& mapExternalElemIDToTimeLevel);

  /*!
   * \brief Function, which stores the information of the local matching faces in the
   *        data structures of the local elements.
   * \param[in] localFaces  - Vector, which contains the internal matching faces of this rank.
   */
  void StoreFaceInfoInLocalElements(const vector<CFaceOfElement>& localFaces);

  /*!
   * \brief Compute 3 grid quality metrics: orthogonality angle, dual cell aspect ratio, and dual cell volume ratio.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeMeshQualityStatistics(const CConfig* config) override;

  /*!
   * \brief Find and store the closest, most normal, neighbor to a vertex.
   * \param[in] config - Definition of the particular problem.
   */
  void FindNormalNeighbor(const CConfig* config) override;

  /*!
   * \brief Read the sensitivity from an input file.
   * \param[in] config - Definition of the particular problem.
   */
  void SetBoundSensitivity(CConfig* config) override;

  /*!
   * \brief Compute the maximum thickness of an airfoil.
   * \return Maximum thickness at a particular section.
   */
  su2double ComputeMaxThickness(su2double* planeP0, su2double* planeNormal, CConfig* config,
                                vector<su2double>& xcoordAirfoil, vector<su2double>& ycoordAirfoil,
                                vector<su2double>& zcoordAirfoil) override;

  /*!
   * \brief Compute the twist of an airfoil.
   * \return Twist at a particular section.
   */
  su2double ComputeTwist(su2double* planeP0, su2double* planeNormal, vector<su2double>& xcoordAirfoil,
                         vector<su2double>& ycoordAirfoil, vector<su2double>& zcoordAirfoil) override;

  /*!
   * \brief Compute the leading/trailing edge location of an airfoil.
   */
  void ComputeWingLeadingTrailing(su2double* leadingEdge, su2double* trailingEdge, su2double* planeP0,
                                  su2double* planeNormal, vector<su2double>& xcoordAirfoil,
                                  vector<su2double>& ycoordAirfoil, vector<su2double>& zcoordAirfoil) override;

  /*!
   * \brief Compute the leading/trailing edge location of a fuselage.
   */
  void ComputeFuselageLeadingTrailing(su2double* leadingEdge, su2double* trailingEdge, su2double* planeP0,
                                      su2double* planeNormal, vector<su2double>& xcoordAirfoil,
                                      vector<su2double>& ycoordAirfoil, vector<su2double>& zcoordAirfoil) override;

  /*!
   * \brief Compute the chord of an airfoil.
   * \return Chord of an airfoil.
   */
  su2double ComputeChord(su2double* planeP0, su2double* planeNormal, vector<su2double>& xcoordAirfoil,
                         vector<su2double>& ycoordAirfoil, vector<su2double>& zcoordAirfoil) override;

  /*!
   * \brief Compute the chord of an airfoil.
   * \return Chord of an airfoil.
   */
  su2double ComputeWidth(su2double* planeP0, su2double* planeNormal, vector<su2double>& xcoordAirfoil,
                         vector<su2double>& ycoordAirfoil, vector<su2double>& zcoordAirfoil) override;

  /*!
   * \brief Compute the chord of an airfoil.
   * \return Chord of an airfoil.
   */
  su2double ComputeWaterLineWidth(su2double* planeP0, su2double* planeNormal, CConfig* config,
                                  vector<su2double>& xcoordAirfoil, vector<su2double>& ycoordAirfoil,
                                  vector<su2double>& zcoordAirfoil) override;

  /*!
   * \brief Compute the chord of an airfoil.
   * \return Chord of an airfoil.
   */
  su2double ComputeHeight(su2double* planeP0, su2double* planeNormal, vector<su2double>& xcoordAirfoil,
                          vector<su2double>& ycoordAirfoil, vector<su2double>& zcoordAirfoil) override;

  /*!
   * \brief Compute the chord of an airfoil.
   * \return Chord of an airfoil.
   */
  su2double ComputeLERadius(su2double* planeP0, su2double* planeNormal, vector<su2double>& xcoordAirfoil,
                            vector<su2double>& ycoordAirfoil, vector<su2double>& zcoordAirfoil) override;

  /*!
   * \brief Compute the thickness of an airfoil.
   */
  su2double ComputeThickness(su2double* planeP0, su2double* planeNormal, su2double location, CConfig* config,
                             vector<su2double>& xcoordAirfoil, vector<su2double>& ycoordAirfoil,
                             vector<su2double>& zcoordAirfoil, su2double& zLoc) override;

  /*!
   * \brief Compute the area of an airfoil.
   * \return Area of an airfoil.
   */
  su2double ComputeArea(su2double* planeP0, su2double* planeNormal, CConfig* config, vector<su2double>& xcoordAirfoil,
                        vector<su2double>& ycoordAirfoil, vector<su2double>& zcoordAirfoil) override;

  /*!
   * \brief Compute the length of an airfoil.
   * \return Area of an airfoil.
   */
  su2double ComputeLength(su2double* planeP0, su2double* planeNormal, CConfig* config, vector<su2double>& xcoordAirfoil,
                          vector<su2double>& ycoordAirfoil, vector<su2double>& zcoordAirfoil) override;

  /*!
   * \brief Compute the dihedral of a wing.
   * \return Dihedral at a particular section.
   */
  su2double ComputeDihedral(su2double* leadingEdgeIm1, su2double* trailingEdgeIm1, su2double* leadingEdgeI,
                            su2double* trailingEdgeI) override;

  /*!
   * \brief Compute the curvature of a wing.
   */
  su2double ComputeCurvature(su2double* leadingEdgeIm1, su2double* trailingEdgeIm1, su2double* leadingEdgeI,
                             su2double* trailingEdgeI, su2double* leadingEdgeIp1, su2double* trailingEdgeIp1) override;

  /*!
   * \brief Evaluate geometrical parameters of a wing.
   */
  void ComputeWing(CConfig* config, bool originalSurface, su2double& wingVolume, su2double& wingMinMaxThickness,
                   su2double& wingMaxMaxThickness, su2double& wingMinChord, su2double& wingMaxChord,
                   su2double& wingMinLERadius, su2double& wingMaxLERadius, su2double& wingMinToC, su2double& wingMaxToC,
                   su2double& wingObjFunMinToC, su2double& wingMaxTwist, su2double& wingMaxCurvature,
                   su2double& wingMaxDihedral) override;

  /*!
   * \brief Evaluate geometrical parameters of a wing.
   */
  void ComputeFuselage(CConfig* config, bool originalSurface, su2double& fuselageVolume, su2double& fuselageWettedArea,
                       su2double& fuselageMinWidth, su2double& fuselageMaxWidth, su2double& fuselageMinWaterLineWidth,
                       su2double& fuselageMaxWaterLineWidth, su2double& fuselageMinHeight, su2double& fuselageMaxHeight,
                       su2double& fuselageMaxCurvature) override;

  /*!
   * \brief Evaluate geometrical parameters of a wing.
   */
  void ComputeNacelle(CConfig* config, bool originalSurface, su2double& nacelleVolume,
                      su2double& nacelleMinMaxThickness, su2double& nacelleMaxMaxThickness, su2double& nacelleMinChord,
                      su2double& nacelleMaxChord, su2double& nacelleMinLERadius, su2double& nacelleMaxLERadius,
                      su2double& nacelleMinToC, su2double& nacelleMaxToC, su2double& nacelleObjFunMinToC,
                      su2double& nacelleMaxTwist) override;

  /*!
   * \brief Read the sensitivity from adjoint solution file and store it.
   * \param[in] config - Definition of the particular problem.
   */
  void SetSensitivity(CConfig* config) override;

  /*!
   * \brief Read the sensitivity from unordered ASCII adjoint solution file and store it.
   * \param[in] config - Definition of the particular problem.
   */
  void ReadUnorderedSensitivity(CConfig* config) override;

  /*!
   * \brief Get the Sensitivity at a specific point.
   * \param[in] iPoint - The point where to get the sensitivity.
   * \param[in] iDim - The component of the dim. vector.
   * \return The sensitivity at point iPoint and dim. iDim.
   */
  inline su2double GetSensitivity(unsigned long iPoint, unsigned short iDim) const override {
    return sensitivity(iPoint, iDim);
  }

  /*!
   * \brief Set the Sensitivity at a specific point.
   * \param[in] iPoint - The point where to get the sensitivity.
   * \param[in] iDim - The component of the dim. vector.
   * \param[in] val - Value of the sensitivity.
   */
  inline void SetSensitivity(unsigned long iPoint, unsigned short iDim, su2double val) override {
    sensitivity(iPoint, iDim) = val;
  }

  /*!
   * \brief Compute an ADT including the coordinates of all viscous markers
   * \param[in] config - Definition of the particular problem.
   * \return pointer to the ADT
   */
  std::unique_ptr<CADTElemClass> ComputeViscousWallADT(const CConfig* config) const override;

  /*!
   * \brief Reduce the wall distance based on an previously constructed ADT.
   * \details The ADT might belong to another zone, giving rise to lower wall distances
   * than those already stored.
   * \param[in] wallADT - The ADT to reduce the wall distance
   * \param[in] config - ignored
   * \param[in] iZone - zone whose markers made the ADT
   */
  void SetWallDistance(CADTElemClass* wallADT, const CConfig* config, unsigned short iZone) override;

  /*!
   * \brief Set wall distances a specific value
   */
  void SetWallDistance(su2double val) override {
    for (unsigned long iPoint = 0; iPoint < GetnPoint(); iPoint++) {
      nodes->SetWallDistance(iPoint, val);
    }
  }

  /*!
   * \brief For streamwise periodicity, find & store a unique reference node on the designated periodic inlet.
   * \param[in] config - Definition of the particular problem.
   */
  void FindUniqueNodePeriodicBound(const CConfig* config) final;

  /*!
   * \brief Get a pointer to the reference node coordinate vector.
   * \return A pointer to the reference node coordinate vector.
   */
  inline const su2double* GetStreamwisePeriodicRefNode(void) const final { return streamwisePeriodicRefNode; }
};
