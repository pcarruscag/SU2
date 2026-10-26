/*!
 * \file CGeometry.hpp
 * \brief Headers of the main subroutines for creating the geometrical structure.
 *        The subroutines and functions are in the <i>CGeometry.cpp</i> file.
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

#include <limits>
#include "../parallelization/mpi_structure.hpp"

#ifdef HAVE_METIS
#include "metis.h"
#endif
#ifdef HAVE_PARMETIS
extern "C" {
#include "parmetis.h"
}
#endif

#include <string>
#include <fstream>
#include <sstream>
#include <cmath>
#include <algorithm>
#include <cstring>
#include <cstdio>
#include <cstdlib>
#include <climits>
#include <memory>
#include <unordered_map>
#include <cstdint>

#include "primal_grid/CPrimalGrid.hpp"
#include "dual_grid/CDualGrid.hpp"
#include "dual_grid/CPoint.hpp"
#include "dual_grid/CEdge.hpp"
#include "dual_grid/CVertex.hpp"
#include "dual_grid/CTurboVertex.hpp"

#include "../CConfig.hpp"
#include "../toolboxes/graph_toolbox.hpp"
#include "../adt/CADTElemClass.hpp"

using namespace std;

/*!
 * \class CGeometry
 * \brief Parent class for defining the geometry of the problem (complete geometry,
 *        multigrid agglomerated geometry, only boundary geometry, etc..)
 * \author F. Palacios
 */
class CGeometry {
 public:
  /*!
   * \brief Aggregates the full symmetric CSR and its LDU split (L strictly-lower, U strictly-upper).
   *        Built together lazily via GetSparsePattern; all three are always valid once non-empty.
   */
  struct LDUSparsePattern {
    CCompressedSparsePatternUL csr; /*!< Full symmetric pattern (with diagonal pointer). */
    CCompressedSparsePatternUL l;   /*!< Strictly-lower part. */
    CCompressedSparsePatternUL u;   /*!< Strictly-upper part. */

    bool empty() const { return csr.empty(); }
  };

 protected:
  enum : size_t { OMP_MIN_SIZE = 32 }; /*!< \brief Chunk size for small loops. */
  enum : size_t { MAXNDIM = 3 };

  const int size{SINGLE_NODE}; /*!< \brief MPI Size. */
  const int rank{MASTER_NODE}; /*!< \brief MPI Rank. */

  unsigned long nPoint{0}, /*!< \brief Number of points of the mesh. */
      nPointDomain{0},     /*!< \brief Number of real points of the mesh. */
      nPointGhost{0},      /*!< \brief Number of ghost points of the mesh. */
      globalNPoint{0},     /*!< \brief Total number of nodes in a simulation across all processors (including halos). */
      globalNPointDomain{
          0},         /*!< \brief Total number of nodes in a simulation across all processors (excluding halos). */
      nElem{0},       /*!< \brief Number of elements of the mesh. */
      globalNElem{0}, /*!< \brief Total number of elements in a simulation across all processors (all types). */
      globalNElemDomain{
          0},       /*!< \brief Total number of elements in a simulation across all processors (excluding halos). */
      nEdge{0},     /*!< \brief Number of edges of the mesh. */
      nFace{0},     /*!< \brief Number of faces of the mesh. */
      nelemEdge{0}, /*!< \brief Number of edges in the mesh. */
      globalNelemEdge{0},      /*!< \brief Total number of edges in the mesh across all processors. */
      nelemTriangle{0},        /*!< \brief Number of triangles in the mesh. */
      globalNelemTriangle{0},  /*!< \brief Total number of triangles in the mesh across all processors. */
      nelemQuad{0},            /*!< \brief Number of quadrangles in the mesh. */
      globalNelemQuad{0},      /*!< \brief Total number of quadrangles in the mesh across all processors. */
      nelemTetra{0},           /*!< \brief Number of tetrahedra in the mesh. */
      globalNelemTetra{0},     /*!< \brief Total number of tetrahedra in the mesh across all processors. */
      nelemHexa{0},            /*!< \brief Number of hexahedra in the mesh. */
      globalNelemHexa{0},      /*!< \brief Total number of hexahedra in the mesh across all processors. */
      nelemPrism{0},           /*!< \brief Number of prisms in the mesh. */
      globalNelemPrism{0},     /*!< \brief Total number of prisms in the mesh across all processors. */
      nelemPyramid{0},         /*!< \brief Number of pyramids in the mesh. */
      globalNelemPyramid{0},   /*!< \brief Total number of pyramids in the mesh across all processors. */
      nelemEdgeBound{0},       /*!< \brief Number of edges on the mesh boundaries. */
      globalNelemEdgeBound{0}, /*!< \brief Total number of edges on the mesh boundaries across all processors. */
      nelemTriangleBound{0},   /*!< \brief Number of triangles on the mesh boundaries. */
      globalNelemTriangleBound{
          0},                  /*!< \brief Total number of triangles on the mesh boundaries across all processors. */
      nelemQuadBound{0},       /*!< \brief Number of quads on the mesh boundaries. */
      globalNelemQuadBound{0}, /*!< \brief Total number of quads on the mesh boundaries across all processors. */
      nNonconvexElements{0};   /*!< \brief Number of nonconvex elements in the mesh. */

  unsigned short nDim{0};       /*!< \brief Number of dimension of the problem. */
  unsigned short nZone{0};      /*!< \brief Number of zones in the problem. */
  unsigned short nMarker{0};    /*!< \brief Number of different markers of the mesh. */
  unsigned short nCommLevel{0}; /*!< \brief Number of non-blocking communication levels. */

  unsigned short mgLevel{0};       /*!< \brief The mesh level index for the current geometry container. */
  unsigned long maxGlobalPoint{0}; /*!< \brief Greater global point in the domain local structure. */

  /*--- Boundary information. ---*/

  short* markerAllSendRecv{nullptr}; /*!< \brief MPI Marker. */
  su2double** customBoundaryTemperature{nullptr};
  su2double** customBoundaryHeatFlux{nullptr};

  /*--- Create vectors and distribute the values among the different planes queues ---*/

  vector<vector<su2double>>
      xcoordPlane; /*!< \brief Vector containing x coordinates of new points appearing on a single plane */
  vector<vector<su2double>>
      ycoordPlane; /*!< \brief Vector containing y coordinates of new points appearing on a single plane */
  vector<vector<su2double>>
      zcoordPlane; /*!< \brief Vector containing z coordinates of new points appearing on a single plane */
  vector<vector<su2double>> faceAreaPlane;   /*!< \brief Vector containing area/volume associated with  new points
                                                 appearing on a single plane */
  vector<vector<unsigned long>> planePoints; /*!< \brief Vector containing points appearing on a single plane */

  vector<su2double> xCoordList; /*!< \brief Vector containing points appearing on a single plane */

#if defined(HAVE_MPI) && defined(HAVE_PARMETIS)
  vector<vector<unsigned long>>
      adjNodes; /*!< \brief Vector of vectors holding each node's adjacency during preparation for ParMETIS. */
  vector<idx_t> adjacency; /*!< \brief Local adjacency array to be input into ParMETIS for partitioning (idx_t is a
                              ParMETIS type defined in their headers). */
  vector<idx_t> xadj; /*!< \brief Index array that points to the start of each node's adjacency in CSR format (needed to
                         interpret the adjacency array).  */
#endif

  /*--- Turbomachinery variables ---*/

  unsigned short* nSpanWiseSections{
      nullptr}; /*!< \brief Number of Span wise section for each turbo marker, indexed by inflow/outflow */
  unsigned short* nSpanSectionsByMarker{nullptr}; /*!< \brief Number of Span wise section for each turbo marker, indexed
                                                     by marker.  Needed for deallocation.*/
  unsigned short nTurboPerf{0};                   /*!< \brief Number of Span wise section for each turbo marker. */
  su2double** spanWiseValue{nullptr};             /*!< \brief Span wise values for each turbo marker. */
  long** nVertexSpan{nullptr};             /*!< \brief number of vertexes for span wise section for each marker.  */
  unsigned long** nTotVertexSpan{nullptr}; /*!< \brief number of vertexes at each span wise section for each marker.  */
  unsigned long nVertexSpanMax[3] = {
      0}; /*!< \brief max number of vertexes for each span section for each marker flag.  */
  su2double*** averageTurboNormal{nullptr}; /*!< \brief Average boundary normal at each span wise section for each
                                               marker in the turbomachinery frame of reference.*/
  su2double*** averageNormal{nullptr}; /*!< \brief Average boundary normal at each span wise section for each marker.*/
  su2double*** averageGridVel{
      nullptr}; /*!< \brief Average boundary grid velocity at each span wise section for each marker.*/
  su2double** averageTangGridVel{
      nullptr}; /*!< \brief Average tangential rotational speed at each span wise section for each marker.*/
  su2double** spanArea{nullptr};        /*!< \brief Area at each span wise section for each marker.*/
  su2double** maxAngularCoord{nullptr}; /*!< \brief Max angular pitch at each span wise section for each marker.*/
  su2double** minAngularCoord{nullptr}; /*!< \brief Max angular pitch at each span wise section for each marker.*/
  su2double** minRelAngularCoord{
      nullptr};                     /*!< \brief Min relative angular coord at each span wise section for each marker.*/
  su2double** turboRadius{nullptr}; /*!< \brief Radius at each span wise section for each marker.*/
  su2double** tangGridVelIn{nullptr};
  su2double** tangGridVelOut{nullptr}; /*!< \brief Average tangential rotational speed at each span wise section for
                                          each turbomachinery marker.*/
  su2double** spanAreaIn{nullptr};
  su2double** spanAreaOut{nullptr}; /*!< \brief Area at each span wise section for each turbomachinery marker.*/
  su2double** turboRadiusIn{nullptr};
  su2double** turboRadiusOut{nullptr}; /*!< \brief Radius at each span wise section for each turbomachinery marker*/

  /*--- Sparsity patterns associated with the geometry. ---*/

  LDUSparsePattern finiteVolumePatternFill0;  /*!< \brief FVM sparsity with 0-fill (structural pattern). */
  LDUSparsePattern finiteVolumePatternFillN;  /*!< \brief FVM sparsity with N-fill (e.g. for ILU-N). */
  LDUSparsePattern finiteElementPatternFill0; /*!< \brief FEM sparsity with 0-fill (structural pattern). */
  LDUSparsePattern finiteElementPatternFillN; /*!< \brief FEM sparsity with N-fill (e.g. for ILU-N). */

  su2vector<su2uint> finiteVolumeLToUTranspMap;  /*!< \brief FVM L-entry -> U-entry of its transpose. */
  su2vector<su2uint> finiteVolumeUToLTranspMap;  /*!< \brief FVM U-entry -> L-entry of its transpose. */
  su2vector<su2uint> finiteElementLToUTranspMap; /*!< \brief FEM L-entry -> U-entry of its transpose. */
  su2vector<su2uint> finiteElementUToLTranspMap; /*!< \brief FEM U-entry -> L-entry of its transpose. */

  /*--- Edge and element colorings. ---*/

  CCompressedSparsePatternUL edgeColoring, /*!< \brief Edge coloring structure for thread-based parallelization. */
      elemColoring;                        /*!< \brief Element coloring structure for thread-based parallelization. */
  unsigned long edgeColorGroupSize{1};     /*!< \brief Size of the edge groups within each color. */
  unsigned long elemColorGroupSize{1};     /*!< \brief Size of the element groups within each color. */

  ColMajorMatrix<uint8_t> coarseGridColorData; /*!< \brief Coarse grid levels, colorized. */

 public:
  /*!< \brief Linelets (mesh lines perpendicular to stretching direction). */
  struct CLineletInfo {
    /*!< \brief Detect isotropic mesh region. */
    static passivedouble AlphaIsotropic() { return 0.8; }
    enum : unsigned long { MAX_LINELET_POINTS = 32 }; /*!< \brief Maximum points per linelet. */

    std::vector<std::vector<unsigned long>> linelets; /*!< \brief Point indices for each linelet. */

    /*!< \brief Index of the linelet of each point ("linelets" transfered to points). */
    std::vector<unsigned> lineletIdx;

    /*!< \brief Signals that a point is not on a linelet. */
    enum : unsigned { NO_LINELET = std::numeric_limits<unsigned>::max() };

    /*!< \brief Coloring for OpenMP parallelization, "linelets" is sorted by color. */
    std::vector<unsigned long> colorOffsets;

    std::vector<uint8_t> lineletColor; /*!< \brief Coloring transfered to points, for visualization. */

    bool computed = false; /*!< \brief Set once the (collective) computation is done, even if a rank has no linelets. */
  };

 protected:
  mutable CLineletInfo lineletInfo;

 public:
  /*--- Main geometric elements of the grid. ---*/

  CPrimalGrid** elem{nullptr};   /*!< \brief Element vector (primal grid information). */
  CPrimalGrid*** bound{nullptr}; /*!< \brief Boundary vector (primal grid information). */
  CPoint* nodes{nullptr};        /*!< \brief Node vector (dual grid information). */
  CEdge* edges{nullptr};         /*!< \brief Edge vector (dual grid information). */
  CVertex*** vertex{nullptr};    /*!< \brief Boundary Vertex vector (dual grid information). */
  CTurboVertex**** turbovertex{
      nullptr}; /*!< \brief Boundary Vertex vector ordered for turbomachinery calculation(dual grid information). */
  unsigned long* nVertex{nullptr};    /*!< \brief Number of vertex for each marker. */
  unsigned long* nElemBound{nullptr}; /*!< \brief Number of elements of the boundary. */
  string* tagToMarker{nullptr};       /*!< \brief Names of boundary markers. */

  /*!< \brief Corrected normals on nodes with shared symmetry markers. */
  vector<std::unordered_map<unsigned long, std::array<su2double, MAXNDIM>>> symmetryNormals;

  /*!< \brief Bool if boundary-marker is straight(2D)/plane(3D) for each local marker. */
  vector<bool> boundIsStraight;
  vector<su2double> surfaceAreaCfgFile; /*!< \brief Total Surface area for all markers. */

  /*--- Partitioning-specific variables ---*/

  unordered_map<unsigned long, unsigned long>
      globalToLocalElem;           /*!< \brief Mapping of global to local index for elements. */
  unsigned long* begNode{nullptr}; /*!< \brief Array containing the first node on each rank due to a linear
                                       partitioning by global index. */
  unsigned long* endNode{
      nullptr}; /*!< \brief Array containing the last node on each rank due to a linear partitioning by global index. */
  unsigned long* nPointLinear{nullptr};     /*!< \brief Array containing the total number of nodes on each rank due to a
                                               linear partioning by global index. */
  unsigned long* nPointCumulative{nullptr}; /*!< \brief Cumulative storage array containing the total number of points
                                               on all prior ranks in the linear partitioning. */

  /*--- Data structures for point-to-point MPI communications. ---*/

  int maxCountPerPoint{0}; /*!< \brief Maximum number of pieces of data sent per vertex in point-to-point comms. */
  int nP2PSend{0};         /*!< \brief Number of sends during point-to-point comms. */
  int nP2PRecv{0};         /*!< \brief Number of receives during point-to-point comms. */
  int* nPointP2PSend{
      nullptr}; /*!< \brief Data structure holding number of vertices for each send in point-to-point comms. */
  int* nPointP2PRecv{
      nullptr}; /*!< \brief Data structure holding number of vertices for each recv in point-to-point comms. */
  int* neighborsP2PSend{
      nullptr}; /*!< \brief Data structure holding the ranks of the neighbors for point-to-point send comms. */
  int* neighborsP2PRecv{
      nullptr}; /*!< \brief Data structure holding the ranks of the neighbors for point-to-point recv comms. */
  map<int, int> p2PSend2Neighbor; /*!< \brief Data structure holding the reverse mapping of the ranks of the neighbors
                                     for point-to-point send comms. */
  map<int, int> p2PRecv2Neighbor; /*!< \brief Data structure holding the reverse mapping of the ranks of the neighbors
                                     for point-to-point recv comms. */
  unsigned long *localPointP2PSend{nullptr}, /*!< \brief Data structure holding the local index of all vertices to be
                                                  sent in point-to-point comms. */
      *localPointP2PRecv{nullptr}; /*!< \brief Data structure holding the local index of all vertices to be received
                                        in point-to-point comms. */
  su2double* bufDP2PRecv{nullptr}; /*!< \brief Data structure for su2double point-to-point receive. */
  su2double* bufDP2PSend{nullptr}; /*!< \brief Data structure for su2double point-to-point send. */
#ifdef CODI_REVERSE_TYPE
  passivedouble* bufPDP2PRecv{nullptr}; /*!< \brief Data structure for passivedouble point-to-point receive. */
  passivedouble* bufPDP2PSend{nullptr}; /*!< \brief Data structure for passivedouble point-to-point send. */
#endif
#ifdef USE_MIXED_PRECISION
  su2mixedfloat* bufF_P2PRecv{nullptr}; /*!< \brief Data structure for su2mixedfloat point-to-point receive. */
  su2mixedfloat* bufF_P2PSend{nullptr}; /*!< \brief Data structure for su2mixedfloat point-to-point send. */
#endif
  unsigned short* bufSP2PRecv{nullptr};  /*!< \brief Data structure for unsigned long point-to-point receive. */
  unsigned short* bufSP2PSend{nullptr};  /*!< \brief Data structure for unsigned long point-to-point send. */
  SU2_MPI::Request* reqP2PSend{nullptr}; /*!< \brief Data structure for point-to-point send requests. */
  SU2_MPI::Request* reqP2PRecv{nullptr}; /*!< \brief Data structure for point-to-point recv requests. */

  using PassiveRequest = typename SelectMPIWrapper<passivedouble>::W::Request;
  PassiveRequest* reqPP2PSend{nullptr}; /*!< \brief Data structure for point-to-point send requests. */
  PassiveRequest* reqPP2PRecv{nullptr}; /*!< \brief Data structure for point-to-point recv requests. */

  /*--- Data structures for periodic communications. ---*/

  int maxCountPerPeriodicPoint{0}; /*!< \brief Maximum number of pieces of data sent per vertex in periodic comms. */
  int nPeriodicSend{0};            /*!< \brief Number of sends during periodic comms. */
  int nPeriodicRecv{0};            /*!< \brief Number of receives during periodic comms. */
  int* nPointPeriodicSend{
      nullptr}; /*!< \brief Data structure holding number of vertices for each send in periodic comms. */
  int* nPointPeriodicRecv{
      nullptr}; /*!< \brief Data structure holding number of vertices for each recv in periodic comms. */
  int* neighborsPeriodicSend{
      nullptr}; /*!< \brief Data structure holding the ranks of the neighbors for periodic send comms. */
  int* neighborsPeriodicRecv{
      nullptr}; /*!< \brief Data structure holding the ranks of the neighbors for periodic recv comms. */
  map<int, int> periodicSend2Neighbor; /*!< \brief Data structure holding the reverse mapping of the ranks of the
                                          neighbors for periodic send comms. */
  map<int, int> periodicRecv2Neighbor; /*!< \brief Data structure holding the reverse mapping of the ranks of the
                                          neighbors for periodic recv comms. */
  unsigned long *localPointPeriodicSend{
      nullptr}, /*!< \brief Data structure holding the local index of all vertices to be sent in periodic comms. */
      *localPointPeriodicRecv{nullptr},  /*!< \brief Data structure holding the local index of all vertices to be
                                              received in periodic comms. */
      *localMarkerPeriodicSend{nullptr}, /*!< \brief Data structure holding the local index of the periodic marker for
                                              a particular vertex to be sent in periodic comms. */
      *localMarkerPeriodicRecv{nullptr}; /*!< \brief Data structure holding the local index of the periodic marker for
                                              a particular vertex to be received in periodic comms. */
  su2double* bufDPeriodicRecv{nullptr};  /*!< \brief Data structure for su2double periodic receive. */
  su2double* bufDPeriodicSend{nullptr};  /*!< \brief Data structure for su2double periodic send. */
  unsigned short* bufSPeriodicRecv{nullptr};  /*!< \brief Data structure for unsigned long periodic receive. */
  unsigned short* bufSPeriodicSend{nullptr};  /*!< \brief Data structure for unsigned long periodic send. */
  SU2_MPI::Request* reqPeriodicSend{nullptr}; /*!< \brief Data structure for periodic send requests. */
  SU2_MPI::Request* reqPeriodicRecv{nullptr}; /*!< \brief Data structure for periodic recv requests. */

  /*--- Mesh quality metrics. ---*/

  vector<su2double> orthogonality; /*!< \brief Measure of dual CV orthogonality angle (0 to 90 deg., 90 being best). */
  vector<su2double> aspectRatio;   /*!< \brief Measure of dual CV aspect ratio (max face area / min face area).  */
  vector<su2double>
      volumeRatio; /*!< \brief Measure of dual CV volume ratio (max sub-element volume / min sub-element volume). */

  const ColMajorMatrix<uint8_t>& coarseGridColor = coarseGridColorData; /*!< \brief Coarse grid levels, colorized. */

  /*!
   * \brief Constructor of the class.
   */
  CGeometry();

  /*!
   * \brief Constructor of the class.
   */
  CGeometry(CConfig* config, unsigned short nDim);

  /*!
   * \brief Destructor of the class.
   */
  virtual ~CGeometry();

  /*!
   * \brief Routine to launch non-blocking recvs only for all periodic communications.
   * \brief Routine to set up persistent data structures for point-to-point MPI communications.
   * \note This routine is called by any class that has loaded data into the generic communication buffers.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void PreprocessP2PComms(CGeometry* geometry, CConfig* config);

  /*!
   * \brief Routine to allocate buffers for point-to-point MPI communications. Also called to dynamically reallocate if
   * not enough memory is found for comms during runtime. \param[in] countPerPoint - Maximum count of the data type
   * per vertex in point-to-point comms, e.g., nPrimvarGrad*nDim.
   */
  void AllocateP2PComms(unsigned short countPerPoint);

  /*!
   * \brief Routine to launch non-blocking recvs only for all point-to-point communication with neighboring partitions.
   * \note This routine is called by any class that has loaded data into the generic communication buffers.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config   - Definition of the particular problem.
   * \param[in] commType - Enumerated type for the quantity to be communicated.
   * \param[in] countPerPoint - Number of variables per point.
   * \param[in] reverse - Boolean controlling forward or reverse communication between neighbors.
   */
  void PostP2PRecvs(CGeometry* geometry, const CConfig* config, CommType commType, unsigned short countPerPoint,
                    bool reverse) const;

  /*!
   * \brief Routine to launch a single non-blocking send once the buffer is loaded for a point-to-point commucation.
   * \note This routine is called by any class that has loaded data into the generic communication buffers.
   * \param[in] geometry     - Geometrical definition of the problem.
   * \param[in] config       - Definition of the particular problem.
   * \param[in] commType     - Enumerated type for the quantity to be communicated.
   * \param[in] countPerPoint - Number of variables per point.
   * \param[in] valIMessage - Index of the message in the order they are stored.
   * \param[in] reverse  - Boolean controlling forward or reverse communication between neighbors.
   */
  void PostP2PSends(CGeometry* geometry, const CConfig* config, CommType commType, unsigned short countPerPoint,
                    int valIMessage, bool reverse) const;

  /*!
   * \brief Returns the COMM_TYPE enum for a given data type.
   */
  template <class T>
  CommType GetCommType() const {
    if constexpr (std::is_same_v<T, su2double>) {
      return CommType::DOUBLE;
    } else if constexpr (std::is_same_v<T, passivedouble>) {
      return CommType::PASSIVE_DOUBLE;
    } else if constexpr (std::is_same_v<T, su2mixedfloat>) {
      return CommType::FLOAT;
    } else {
      static_assert(std::is_same_v<T, unsigned short>);
      return CommType::UNSIGNED_SHORT;
    }
  }

  /*!
   * \brief Returns the send buffer for a given data type.
   */
  template <class T>
  auto* GetP2PSendBuf() const {
    if constexpr (std::is_same_v<T, su2double>) {
      return bufDP2PSend;
#ifdef CODI_REVERSE_TYPE
    } else if constexpr (std::is_same_v<T, passivedouble>) {
      return bufPDP2PSend;
#endif
#ifdef USE_MIXED_PRECISION
    } else if constexpr (std::is_same_v<T, su2mixedfloat>) {
      return bufF_P2PSend;
#endif
    } else {
      static_assert(std::is_same_v<T, unsigned short>);
      return bufSP2PSend;
    }
  }

  /*!
   * \brief Returns the receive buffer for a given data type.
   */
  template <class T>
  auto* GetP2PRecvBuf() const {
    if constexpr (std::is_same_v<T, su2double>) {
      return bufDP2PRecv;
#ifdef CODI_REVERSE_TYPE
    } else if constexpr (std::is_same_v<T, passivedouble>) {
      return bufPDP2PRecv;
#endif
#ifdef USE_MIXED_PRECISION
    } else if constexpr (std::is_same_v<T, su2mixedfloat>) {
      return bufF_P2PRecv;
#endif
    } else {
      static_assert(std::is_same_v<T, unsigned short>);
      return bufSP2PRecv;
    }
  }

  /*!
   * \brief Returns the send requests for a given data type.
   */
  template <class T>
  auto* GetP2PSendReq() const {
    if constexpr (std::is_same_v<T, su2double>) {
      return reqP2PSend;
    } else if constexpr (std::is_same_v<T, passivedouble> || std::is_same_v<T, su2mixedfloat>) {
      return reqPP2PSend;
    } else {
      static_assert(std::is_same_v<T, unsigned short>);
      return reqP2PSend;
    }
  }

  /*!
   * \brief Returns the receive requests for a given data type.
   */
  template <class T>
  auto* GetP2PRecvReq() const {
    if constexpr (std::is_same_v<T, su2double>) {
      return reqP2PRecv;
    } else if constexpr (std::is_same_v<T, passivedouble> || std::is_same_v<T, su2mixedfloat>) {
      return reqPP2PRecv;
    } else {
      static_assert(std::is_same_v<T, unsigned short>);
      return reqP2PRecv;
    }
  }

  /*!
   * \brief Routine to set up persistent data structures for periodic communications.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  void PreprocessPeriodicComms(CGeometry* geometry, CConfig* config);

  /*!
   * \brief Routine to allocate buffers for periodic communications. Also called to dynamically reallocate if not enough
   * memory is found for comms during runtime. \param[in] countPerPeriodicPoint - Maximum count of the data type per
   * vertex in periodic comms, e.g., nPrimvarGrad*nDim.
   */
  void AllocatePeriodicComms(unsigned short countPerPeriodicPoint);

  /*!
   * \brief Routine to launch non-blocking recvs only for all periodic communication with neighboring partitions.
   * \note This routine is called by any class that has loaded data into the generic communication buffers.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config   - Definition of the particular problem.
   * \param[in] commType - Enumerated type for the quantity to be communicated.
   * \param[in] countPerPeriodicPoint - Number of variables per point.
   */
  void PostPeriodicRecvs(CGeometry* geometry, const CConfig* config, CommType commType,
                         unsigned short countPerPeriodicPoint);

  /*!
   * \brief Routine to launch a single non-blocking send once the buffer is loaded for a periodic commucation.
   * \note This routine is called by any class that has loaded data into the generic communication buffers.
   * \param[in] geometry     - Geometrical definition of the problem.
   * \param[in] config       - Definition of the particular problem.
   * \param[in] commType     - Enumerated type for the quantity to be communicated.
   * \param[in] countPerPeriodicPoint - Number of variables per point.
   * \param[in] valIMessage - Index of the message in the order they are stored.
   */
  void PostPeriodicSends(CGeometry* geometry, const CConfig* config, CommType commType,
                         unsigned short countPerPeriodicPoint, int valIMessage) const;

  /*!
   * \brief Helper function to define the type and number of variables per point for each communication type.
   * \param[in] config - Definition of the particular problem.
   * \param[in] commType - Enumerated type for the quantity to be communicated.
   * \param[out] countPerPoint - Number of communicated variables per point.
   * \param[out] mpiType - Enumerated type for the datatype of the quantity to be communicated.
   */
  void GetCommCountAndType(const CConfig* config, MpiQuantities commType, unsigned short& countPerPoint,
                           CommType& mpiType) const;

  /*!
   * \brief Routine to load a geometric quantity into the data structures for MPI point-to-point communication and to
   *        launch non-blocking sends and recvs for all point-to-point communication with neighboring partitions.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config   - Definition of the particular problem.
   * \param[in] commType - Enumerated type for the quantity to be communicated.
   */
  void InitiateComms(CGeometry* geometry, const CConfig* config, MpiQuantities commType) const;

  /*!
   * \brief Routine to complete the set of non-blocking communications launched by InitiateComms() and unpacking of the
   * data into the geometry class. \param[in] geometry - Geometrical definition of the problem. \param[in] config   -
   * Definition of the particular problem. \param[in] commType - Enumerated type for the quantity to be unpacked.
   */
  void CompleteComms(CGeometry* geometry, const CConfig* config, MpiQuantities commType);

  /*!
   * \brief Get number of coordinates.
   * \return Number of coordinates.
   */
  inline unsigned short GetnDim() const { return nDim; }

  /*!
   * \brief Get number of zones.
   * \return Number of zones.
   */
  inline unsigned short GetnZone() const { return nZone; }

  /*!
   * \brief Get number of points.
   * \return Number of points.
   */
  inline unsigned long GetnPoint() const { return nPoint; }

  /*!
   * \brief Get number of real points (that belong to the domain).
   * \return Number of real points.
   */
  inline unsigned long GetnPointDomain() const { return nPointDomain; }

  /*!
   * \brief Retrieve total number of nodes in a simulation across all processors (including halos).
   * \return Total number of nodes in a simulation across all processors (including halos).
   */
  inline unsigned long GetGlobalNPoint() const { return globalNPoint; }

  /*!
   * \brief Retrieve total number of nodes in a simulation across all processors (excluding halos).
   * \return Total number of nodes in a simulation across all processors (excluding halos).
   */
  inline unsigned long GetGlobalNPointDomain() const { return globalNPointDomain; }

  /*!
   * \brief Get number of elements.
   * \return Number of elements.
   */
  inline unsigned long GetnElem() const { return nElem; }

  /*!
   * \brief Get number of edges.
   * \return Number of edges.
   */
  inline unsigned long GetnEdge() const { return nEdge; }

  /*!
   * \brief Get number of markers.
   * \return Number of markers.
   */
  inline unsigned short GetnMarker() const { return nMarker; }

  /*!
   * \brief Get number of vertices.
   * \param[in] marker - Marker of the boundary.
   * \return Number of vertices.
   */
  inline const su2double* GetSpanWiseValue(unsigned short marker) const { return spanWiseValue[marker - 1]; }

  /*!
   * \brief Get number of vertices.
   * \param[in] marker - Marker of the boundary.
   * \return Number of vertices.
   */
  inline unsigned long GetnVertex(unsigned short marker) const { return nVertex[marker]; }

  /*!
   * \brief Get number of span wise section.
   * \param[in] markerFlag - flag of the turbomachinery boundary.
   * \return Number of span wise section.
   */
  inline unsigned short GetnSpanWiseSections(unsigned short markerFlag) const {
    return nSpanWiseSections[markerFlag - 1];
  }

  /*!
   * \brief Get number of vertices.
   * \param[in] marker - Marker of the boundary.
   * \return Number of vertices.
   */
  inline unsigned long GetnVertexSpan(unsigned short marker, unsigned short span) const {
    return nVertexSpan[marker][span];
  }

  /*!
   * \brief Get number of frequencies per span for NRBC.
   * \param[in] marker - Marker of the boundary.
   * \return Number of frequencies for NRBC.
   */
  inline unsigned long GetnFreqSpan(unsigned short marker, unsigned short span) const {
    return (nTotVertexSpan[marker][span] / 2 - 1);
  }

  /*!
   * \brief Get number of vertices.
   * \param[in] val_marker - Marker of the boundary.
   * \return Number of vertices.
   */
  inline unsigned long GetnVertexSpanMax(unsigned short markerFlag) const { return nVertexSpanMax[markerFlag]; }

  /*!
   * \brief Get number of max frequencies for initializing the Fourier Coefficient for NR BC.
   * \param[in] markerFlag - Marker of the boundary.
   * \return Number of frequencies.
   */
  inline unsigned long GetnFreqSpanMax(unsigned short markerFlag) const { return (nVertexSpanMax[markerFlag] / 2 - 1); }

  /*!
   * \brief Get number of vertices.
   * \param[in] val_marker - Marker of the boundary.
   * \return Number of vertices.
   */
  inline void SetnVertexSpanMax(unsigned short markerFlag, unsigned long nVertMax) {
    nVertexSpanMax[markerFlag] = nVertMax;
  }

  /*!
   * \brief Get the edge index from using the nodes of the edge.
   * \param[in] firstPoint - First point of the edge.
   * \param[in] secondPoint - Second point of the edge.
   * \param[in] error - Throw error if edge does not exist.
   * \return Index of the edge.
   */
  inline long FindEdge(unsigned long firstPoint, unsigned long secondPoint, bool error = true) const {
    for (unsigned short iNode = 0; iNode < nodes->GetnPoint(firstPoint); iNode++) {
      auto iPoint = nodes->GetPoint(firstPoint, iNode);
      if (iPoint == secondPoint) return nodes->GetEdge(firstPoint, iNode);
    }
    if (error) {
      char buf[100];
      SPRINTF(buf, "Can't find the edge that connects %lu and %lu.", firstPoint, secondPoint);
      SU2_MPI::Error(buf, CURRENT_FUNCTION);
    }
    return -1;
  }

  /*!
   * \brief Get the edge index from using the nodes of the edge.
   * \param[in] firstPoint - First point of the edge.
   * \param[in] secondPoint - Second point of the edge.
   * \return Index of the edge.
   */
  inline bool CheckEdge(unsigned long firstPoint, unsigned long secondPoint) const {
    return FindEdge(firstPoint, secondPoint, false) >= 0;
  }

  /*!
   * \brief Create a file for testing the geometry.
   */
  void TestGeometry() const;

  /*!
   * \brief A virtual member.
   * \param[in] nmarker - Number of markers.
   */
  inline void SetnMarker(unsigned short nmarker) { nMarker = nmarker; }

  /*!
   * \brief Set the number of dimensions of the problem.
   * \param[in] valNDim - Number of dimensions.
   */
  inline void SetnDim(unsigned short valNDim) { nDim = valNDim; }

  /*!
   * \brief Get the index of a marker.
   * \param[in] marker - Marker of the boundary.
   * \return Index of the marker in the grid defintion.
   */
  inline string GetMarkerTag(unsigned short marker) const { return tagToMarker[marker]; }

  /*!
   * \brief Set index of a marker.
   * \param[in] marker - Marker of the boundary.
   * \param[in] index - Index of the marker.
   */
  inline void SetMarkerTag(unsigned short marker, string index) { tagToMarker[marker] = std::move(index); }

  /*!
   * \brief Set the number of boundary elements.
   * \param[in] marker - Marker of the boundary.
   * \param[in] nelemBound - Number of boundary elements.
   */
  inline void SetnElemBound(unsigned short marker, unsigned long nelemBound) { nElemBound[marker] = nelemBound; }

  /*!
   * \brief Set the number of grid points.
   * \param[in] npoint - Number of grid points.
   */
  inline void SetnPoint(unsigned long npoint) { nPoint = npoint; }

  /*!
   * \brief Set the number of grid points in the domain.
   * \param[in] npoint - Number of grid points in the domain.
   */
  inline void SetnPointDomain(unsigned long npoint) { nPointDomain = npoint; }

  /*!
   * \brief Set the value of the total number of points globally in the simulation.
   * \param[in] globalNpoint - Global number of points in the mesh (excluding halos).
   */
  void SetGlobalNPointDomain(unsigned long globalNpoint) { globalNPointDomain = globalNpoint; }

  /*!
   * \brief Set the number of grid elements.
   * \param[in] nelem - Number of grid elements.
   */
  inline void SetnElem(unsigned long nelem) { nElem = nelem; }

  /*!
   * \brief Get the number of boundary elements.
   * \param[in] marker - Marker of the boundary.
   */
  inline unsigned long GetnElemBound(unsigned short marker) const { return nElemBound[marker]; }

  /*!
   * \brief Get the number of elements in vtk fortmat.
   */
  inline unsigned long GetMaxGlobalPoint() const { return maxGlobalPoint; }

  /*!
   * \brief Finds face of element.
   * \param[in] firstElem - Identification of the first element.
   * \param[in] secondElem - Identification of the second element.
   * \param[in] faceFirstElem - Index of the common face for the first element.
   * \param[in] faceSecondElem - Index of the common face for the second element.
   */
  inline virtual bool FindFace(unsigned long firstElem, unsigned long secondElem, unsigned short& faceFirstElem,
                               unsigned short& faceSecondElem) {
    return false;
  }

  /*!
   * \brief Sets area to be positive in Z direction.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void SetPositiveZArea(CConfig* config) {}

  /*!
   * \brief Set connectivity between points.
   */
  inline virtual void SetPointConnectivity() {}

  /*!
   * \brief Orders the RCM.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void SetRCMOrdering(CConfig* config) {}

  /*!
   * \brief Connects elements  .
   */
  inline virtual void SetElementConnectivity() {}

  /*!
   * \brief Sets the edges of an elemment.
   */
  void SetEdges();

  /*!
   * \brief Sets the faces of an element..
   */
  void SetFaces();

  /*!
   * \brief Sets the boundary volume.
   */
  inline virtual void SetBoundVolume() {}

  /*!
   * \brief Sets the vertices.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void SetVertex(const CConfig* config) {}

  /*!
   * \brief Computes the N span.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iZone - Zone of the problem
   * \param[in] markerFlag - Marker being used
   * \param[in] allocate
   */
  inline virtual void ComputeNSpan(CConfig* config, unsigned short iZone, unsigned short markerFlag, bool allocate) {}

  /*!
   * \brief Set vertices for turbomachinery problems.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iZone - Zone of the problem
   * \param[in] markerFlag - Marker being used
   * \param[in] allocate
   */
  inline virtual void SetTurboVertex(CConfig* config, unsigned short iZone, unsigned short markerFlag, bool allocate) {}

  /*!
   * \brief A virtual member.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iZone - Zone of the problem
   * \param[in] markerFlag - Marker being used
   */
  inline virtual void UpdateTurboVertex(CConfig* config, unsigned short iZone, unsigned short markerFlag) {}

  /*!
   * \brief A virtual member.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iZone - Zone of the problem
   * \param[in] markerFlag - Marker being used
   * \param[in] allocate
   */
  inline virtual void SetAvgTurboValue(CConfig* config, unsigned short iZone, unsigned short markerFlag,
                                       bool allocate) {}

  /*!
   * \brief A virtual member.
   * \param[in] config - Definition of the particular problem.
   * \param[in] allocate
   */
  inline virtual void GatherInOutAverageValues(CConfig* config, bool allocate) {}

  /*!
   * \brief Store all the turboperformance in the solver in final zone.
   * \param[in] donorGeometry  - Solution from the donor mesh.
   * \param[in] target_geometry - Solution from the target mesh.
   * \param[in] donorZone       - counter of the donor solution
   */
  inline virtual void SetAvgTurboGeoValues(const CConfig* donorConfig, CGeometry* donorGeometry,
                                           unsigned short donorZone){};

  /*!
   * \brief Set max length.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void SetMaxLength(CConfig* config) {}

  /*!
   * \brief  Sets control volume.
   * \param[in] config - Definition of the particular problem.
   * \param[in] action - Allocate or not the new elements.
   */
  inline virtual void SetControlVolume(CConfig* config, unsigned short action) {}

  /*!
   * \brief A virtual member.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void VisualizeControlVolume(const CConfig* config) const {}

  /*!
   * \brief A virtual member.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void MatchActuatorDisk(const CConfig* config) {}

  /*!
   * \brief Match periodic boundary points using coordinate-based matching.
   * \details Gathers coordinates from all ranks via MPI, applies the rotation/translation
   * for the periodic pair, and finds the nearest neighbor. Works on both fine and coarse grids.
   * \param[in] config - Definition of the particular problem.
   * \param[in] periodic - Index of the periodic marker pair.
   */
  virtual void MatchPeriodic(const CConfig* config, unsigned short periodic);

  /*!
   * \brief A virtual member.
   * \param[in] config - Definition of the particular problem.
   * \param[in] action - Allocate or not the new elements.
   */
  inline virtual void SetBoundControlVolume(const CConfig* config, unsigned short action) {}

  /*!
   * \brief Computes modified normals at intersecting symmetry planes.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeModifiedSymmetryNormals(const CConfig* config);

  /*!
   * \brief A virtual member.
   * \param[in] configFilename - Name of the file where the tecplot information is going to be stored.
   */
  inline virtual void SetTecPlot(char configFilename[MAX_STRING_SIZE], bool newFile) {}

  /*!
   * \brief A virtual member.
   * \param[in] meshFilename - Name of the file where the tecplot information is going to be stored.
   * \param[in] newFile - Boolean to decide if aopen a new file or add to a old one
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void SetBoundTecPlot(char meshFilename[MAX_STRING_SIZE], bool newFile, CConfig* config) {}

  /*!
   * \brief A virtual member.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void CheckIntElemOrientation(const CConfig* config) {}

  /*!
   * \brief A virtual member.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void CheckBoundElemOrientation(const CConfig* config) {}

  /*!
   * \brief A virtual member.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void SetColorGrid(CConfig* config) {}

  /*!
   * \brief A virtual member.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void SetColorGridParallel(const CConfig* config) {}

  /*!
   * \brief A virtual member.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void SetColorFEMGridParallel(CConfig* config) {}

  /*!
   * \brief A virtual member.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void DivideConnectivity(CConfig* config, unsigned short elemType) {}

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] val_domain - Number of domains for parallelization purposes.
   */
  inline virtual void SetSendReceive(const CConfig* config) {}

  /*!
   * \brief A virtual member.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] val_domain - Number of domains for parallelization purposes.
   */
  inline virtual void SetBoundaries(CConfig* config) {}

  /*!
   * \brief A virtual member.
   * \param[in] fineGrid - Geometrical definition of the problem.
   */
  inline virtual void SetCoord(const CGeometry* fineGrid) {}

  /*!
   * \brief A virtual member.
   * \param[in] fineGrid - Geometrical definition of the problem.
   * \param[in] marker - Index of the boundary marker.
   */
  inline virtual void SetMultiGridWallHeatFlux(const CGeometry* fineGrid, unsigned short marker) {}

  /*!
   * \brief A virtual member.
   * \param[in] fineGrid - Geometrical definition of the problem.
   * \param[in] marker - Index of the boundary marker.
   */
  inline virtual void SetMultiGridWallTemperature(const CGeometry* fineGrid, unsigned short marker) {}

  /*!
   * \brief A virtual member.
   * \param[in] fineGrid - Geometrical definition of the child grid (for multigrid).
   */
  inline virtual void SetPointConnectivity(const CGeometry* fineGrid) {}

  /*!
   * \brief A virtual member.
   * \param[in] fineGrid - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void SetVertex(const CGeometry* fineGrid, const CConfig* config) {}

  /*!
   * \brief A virtual member.
   * \param[in] fineGrid - Geometrical definition of the problem.
   * \param[in] action - Allocate or not the new elements.
   */
  inline virtual void SetControlVolume(const CGeometry* fineGrid, unsigned short action) {}

  /*!
   * \brief A virtual member.
   * \param[in] fineGrid - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] action - Allocate or not the new elements.
   */
  inline virtual void SetBoundControlVolume(const CGeometry* fineGrid, const CConfig* config, unsigned short action) {}

  /*!
   * \brief A virtual member.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void SetBoundSensitivity(CConfig* config) {}

  /*!
   * \brief Set the data containers for customized boundary conditions.
   * \param[in] config - Definition of the particular problem.
   */
  void SetCustomBoundary(CConfig* config);

  /*!
   * \brief General interface for setting the velocity in the geometry during motion ramps
   * \param[in] config - config class
   * \param[in] ramp_flag - flag for type of ramp
   * \param[in] print - bool to print update to screen
   */
  void SetVelocity(CConfig* config, bool print) {
    if (config->GetKindGridMovement() == EnumGridmovement::ROTATING_FRAME)
      SetRotationalVelocity(config, print);
    else if (config->GetKindGridMovement() == EnumGridmovement::STEADY_TRANSLATION)
      SetTranslationalVelocity(config, print);
  };

  /*!
   * \brief Set cartesian grid velocity based on rotational speed and axis.
   * \param[in] config - Definition of the particular problem.
   * \param[in] print - Display information on screen.
   */
  void SetRotationalVelocity(const CConfig* config, bool print = false);

  /*!
   * \brief Set the rotational velocity of the points on the shroud markers to 0.
   * \param[in] config - Definition of the particular problem.
   */
  void SetShroudVelocity(const CConfig* config);

  /*!
   * \brief Set the translational velocity at each node.
   * \param[in] config - Definition of the particular problem.
   * \param[in] print - Display information on screen.
   */
  void SetTranslationalVelocity(const CConfig* config, bool print = false);

  /*!
   * \brief Set the translational/rotational velocity for all moving walls.
   * \param[in] config - Definition of the particular problem.
   * \param[in] print - Display information on screen.
   */
  void SetWallVelocity(const CConfig* config, bool print = false);

  /*!
   * \brief Set the grid velocity via finite differencing at each node.
   * \param[in] config - Definition of the particular problem.
   */
  void SetGridVelocity(const CConfig* config);

  /*!
   * \brief A virtual member.
   * \param[in] fineGrid - Geometry of the fine mesh.
   */
  inline virtual void SetRestrictedGridVelocity(const CGeometry* fineGrid) {}

  /*!
   * \brief Compute the surface area of all global markers.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeSurfaceAreaCfgFile(const CConfig* config);

  /*!
   * \brief Get global Surface Area to a local marker.
   * \param[in] config - Definition of the particular problem.
   * \param[in] marker - Local surface marker.
   * \return Global Surface Area to the local marker
   */
  su2double GetSurfaceArea(const CConfig* config, unsigned short marker) const;

  /*!
   * \brief Check if a boundary is straight(2D) / plane(3D) for EULER_WALL and SYMMETRY_PLANE
   *        only and store the information in boundIsStraight. For all other boundary types
   *        this will return false and could therfore be wrong. Used ultimately for BC_Slip_Wall.
   * \param[in] config - Definition of the particular problem.
   * \param[in] printOnScreen - Boolean whether to print result on screen.
   */
  void ComputeSurfStraightness(const CConfig* config, bool printOnScreen);

  /*!
   * \brief Find and store all vertices on a sharp corner in the geometry.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeSurfCurvature(CConfig* config);

  /*!
   * \brief A virtual member.
   * \param[in] config - Definition of the particular problem.
   */
  void ComputeAirfoilSection(su2double* planeP0, su2double* planeNormal, su2double minXCoord, su2double maxXCoord,
                             su2double minYCoord, su2double maxYCoord, su2double minZCoord, su2double maxZCoord,
                             const su2double* flowVariable, vector<su2double>& xcoordAirfoil,
                             vector<su2double>& ycoordAirfoil, vector<su2double>& zcoordAirfoil,
                             vector<su2double>& variableAirfoil, bool originalSurface, CConfig* config);

  /*!
   * \brief A virtual member.
   */
  virtual su2double ComputeMaxThickness(su2double* planeP0, su2double* planeNormal, CConfig* config,
                                        vector<su2double>& xcoordAirfoil, vector<su2double>& ycoordAirfoil,
                                        vector<su2double>& zcoordAirfoil) {
    return 0.0;
  }

  /*!
   * \brief A virtual member.
   */
  virtual su2double ComputeTwist(su2double* planeP0, su2double* planeNormal, vector<su2double>& xcoordAirfoil,
                                 vector<su2double>& ycoordAirfoil, vector<su2double>& zcoordAirfoil) {
    return 0.0;
  }

  /*!
   * \brief A virtual member.
   */
  virtual su2double ComputeChord(su2double* planeP0, su2double* planeNormal, vector<su2double>& xcoordAirfoil,
                                 vector<su2double>& ycoordAirfoil, vector<su2double>& zcoordAirfoil) {
    return 0.0;
  }

  /*!
   * \brief A virtual member.
   */
  virtual su2double ComputeWidth(su2double* planeP0, su2double* planeNormal, vector<su2double>& xcoordAirfoil,
                                 vector<su2double>& ycoordAirfoil, vector<su2double>& zcoordAirfoil) {
    return 0.0;
  }

  /*!
   * \brief A virtual member.
   */
  virtual su2double ComputeWaterLineWidth(su2double* planeP0, su2double* planeNormal, CConfig* config,
                                          vector<su2double>& xcoordAirfoil, vector<su2double>& ycoordAirfoil,
                                          vector<su2double>& zcoordAirfoil) {
    return 0.0;
  }

  /*!
   * \brief A virtual member.
   */
  virtual su2double ComputeHeight(su2double* planeP0, su2double* planeNormal, vector<su2double>& xcoordAirfoil,
                                  vector<su2double>& ycoordAirfoil, vector<su2double>& zcoordAirfoil) {
    return 0.0;
  }

  /*!
   * \brief A virtual member.
   */
  virtual su2double ComputeLERadius(su2double* planeP0, su2double* planeNormal, vector<su2double>& xcoordAirfoil,
                                    vector<su2double>& ycoordAirfoil, vector<su2double>& zcoordAirfoil) {
    return 0.0;
  }

  /*!
   * \brief A virtual member.
   */
  virtual su2double ComputeThickness(su2double* planeP0, su2double* planeNormal, su2double location, CConfig* config,
                                     vector<su2double>& xcoordAirfoil, vector<su2double>& ycoordAirfoil,
                                     vector<su2double>& zcoordAirfoil, su2double& zLoc) {
    return 0.0;
  }

  /*!
   * \brief A virtual member.
   */
  virtual su2double ComputeArea(su2double* planeP0, su2double* planeNormal, CConfig* config,
                                vector<su2double>& xcoordAirfoil, vector<su2double>& ycoordAirfoil,
                                vector<su2double>& zcoordAirfoil) {
    return 0.0;
  }

  /*!
   * \brief A virtual member.
   */
  virtual su2double ComputeLength(su2double* planeP0, su2double* planeNormal, CConfig* config,
                                  vector<su2double>& xcoordAirfoil, vector<su2double>& ycoordAirfoil,
                                  vector<su2double>& zcoordAirfoil) {
    return 0.0;
  }

  /*!
   * \brief A virtual member.
   */
  virtual void ComputeWingLeadingTrailing(su2double* leadingEdge, su2double* trailingEdge, su2double* planeP0,
                                          su2double* planeNormal, vector<su2double>& xcoordAirfoil,
                                          vector<su2double>& ycoordAirfoil, vector<su2double>& zcoordAirfoil) {}

  /*!
   * \brief A virtual member.
   */
  virtual void ComputeFuselageLeadingTrailing(su2double* leadingEdge, su2double* trailingEdge, su2double* planeP0,
                                              su2double* planeNormal, vector<su2double>& xcoordAirfoil,
                                              vector<su2double>& ycoordAirfoil, vector<su2double>& zcoordAirfoil) {}

  /*!
   * \brief A virtual member.
   */
  virtual su2double ComputeDihedral(su2double* leadingEdgeIm1, su2double* trailingEdgeIm1, su2double* leadingEdgeI,
                                    su2double* trailingEdgeI) {
    return 0.0;
  }

  /*!
   * \brief A virtual member.
   */
  virtual su2double ComputeCurvature(su2double* leadingEdgeIm1, su2double* trailingEdgeIm1, su2double* leadingEdgeI,
                                     su2double* trailingEdgeI, su2double* leadingEdgeIp1, su2double* trailingEdgeIp1) {
    return 0.0;
  }

  /*!
   * \brief A virtual member.
   */
  virtual void ComputeWing(CConfig* config, bool originalSurface, su2double& wingVolume, su2double& wingMinMaxThickness,
                           su2double& wingMaxMaxThickness, su2double& wingMinChord, su2double& wingMaxChord,
                           su2double& wingMinLERadius, su2double& wingMaxLERadius, su2double& wingMinToC,
                           su2double& wingMaxToC, su2double& wingObjFunMinToC, su2double& wingMaxTwist,
                           su2double& wingMaxCurvature, su2double& wingMaxDihedral) {}

  /*!
   * \brief A virtual member.
   */
  virtual void ComputeFuselage(CConfig* config, bool originalSurface, su2double& fuselageVolume,
                               su2double& fuselageWettedArea, su2double& fuselageMinWidth, su2double& fuselageMaxWidth,
                               su2double& fuselageMinWaterLineWidth, su2double& fuselageMaxWaterLineWidth,
                               su2double& fuselageMinHeight, su2double& fuselageMaxHeight,
                               su2double& fuselageMaxCurvature) {}

  /*!
   * \brief A virtual member.
   */
  virtual void ComputeNacelle(CConfig* config, bool originalSurface, su2double& nacelleVolume,
                              su2double& nacelleMinMaxThickness, su2double& nacelleMaxMaxThickness,
                              su2double& nacelleMinChord, su2double& nacelleMaxChord, su2double& nacelleMinLERadius,
                              su2double& nacelleMaxLERadius, su2double& nacelleMinToC, su2double& nacelleMaxToC,
                              su2double& nacelleObjFunMinToC, su2double& nacelleMaxTwist) {}

  /*!
   * \brief A virtual member.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void FindNormalNeighbor(const CConfig* config) {}

  /*!
   * \brief A virtual member.
   */
  inline virtual void SetGlobalToLocalPoint() {}

  /*!
   * \brief A virtual member.
   * \param[in] ipoint - Global point.
   * \return Local index that correspond with the global index.
   */
  inline virtual long GetGlobalToLocalPoint(unsigned long ipoint) const { return 0; }

  /*!
   * \brief Retrieve total number of elements in a simulation across all processors.
   * \return Total number of elements in a simulation across all processors.
   */
  inline unsigned long GetGlobalNElem() const { return globalNElem; }

  /*!
   * \brief  Retrieve total number of elements in a simulation across all processors (excluding halos).
   * \return Total number of elements in a simulation across all processors (excluding halos).
   */
  inline unsigned long GetGlobalNElemDomain() const { return globalNElemDomain; }

  /*!
   * \brief Retrieve total number of triangular elements in a simulation across all processors.
   * \return Total number of line elements in a simulation across all processors.
   */
  inline unsigned long GetGlobalNElemLine() const { return globalNelemEdge; }

  /*!
   * \brief Retrieve total number of triangular elements in a simulation across all processors.
   * \return Total number of triangular elements in a simulation across all processors.
   */
  inline unsigned long GetGlobalNElemTria() const { return globalNelemTriangle; }

  /*!
   * \brief Retrieve total number of quadrilateral elements in a simulation across all processors.
   * \return Total number of quadrilateral elements in a simulation across all processors.
   */
  inline unsigned long GetGlobalNElemQuad() const { return globalNelemQuad; }

  /*!
   * \brief Retrieve total number of tetrahedral elements in a simulation across all processors.
   * \return Total number of tetrahedral elements in a simulation across all processors.
   */
  inline unsigned long GetGlobalNElemTetr() const { return globalNelemTetra; }

  /*!
   * \brief Retrieve total number of hexahedral elements in a simulation across all processors.
   * \return Total number of hexahedral elements in a simulation across all processors.
   */
  inline unsigned long GetGlobalNElemHexa() const { return globalNelemHexa; }

  /*!
   * \brief Retrieve total number of prism elements in a simulation across all processors.
   * \return Total number of prism elements in a simulation across all processors.
   */
  inline unsigned long GetGlobalNElemPris() const { return globalNelemPrism; }

  /*!
   * \brief Retrieve total number of pyramid elements in a simulation across all processors.
   * \return Total number of pyramid elements in a simulation across all processors.
   */
  inline unsigned long GetGlobalNElemPyra() const { return globalNelemPyramid; }

  /*!
   * \brief Get number of triangular elements.
   * \return Number of line elements.
   */
  inline unsigned long GetnElemLine() const { return nelemEdge; }

  /*!
   * \brief Get number of triangular elements.
   * \return Number of triangular elements.
   */
  inline unsigned long GetnElemTria() const { return nelemTriangle; }

  /*!
   * \brief Get number of quadrilateral elements.
   * \return Number of quadrilateral elements.
   */
  inline unsigned long GetnElemQuad() const { return nelemQuad; }

  /*!
   * \brief Get number of tetrahedral elements.
   * \return Number of tetrahedral elements.
   */
  inline unsigned long GetnElemTetr() const { return nelemTetra; }

  /*!
   * \brief Get number of hexahedral elements.
   * \return Number of hexahedral elements.
   */
  inline unsigned long GetnElemHexa() const { return nelemHexa; }

  /*!
   * \brief Get number of prism elements.
   * \return Number of prism elements.
   */
  inline unsigned long GetnElemPris() const { return nelemPrism; }

  /*!
   * \brief Get number of pyramid elements.
   * \return Number of pyramid elements.
   */
  inline unsigned long GetnElemPyra() const { return nelemPyramid; }

  /*!
   * \brief Get x coords of geometrical planes in the mesh
   */
  inline vector<vector<su2double>> GetXCoord() const { return xcoordPlane; }

  /*!
   * \brief Get y coords of geometrical planes in the mesh
   */
  inline vector<vector<su2double>> GetYCoord() const { return ycoordPlane; }

  /*!
   * \brief Get z coords of geometrical planes in the mesh
   */
  inline vector<vector<su2double>> GetZCoord() const { return zcoordPlane; }

  /*!
   * \brief Get all points on a geometrical plane in the mesh
   */
  inline vector<vector<unsigned long>> GetPlanarPoints() const { return planePoints; }

  /*!
   * \brief Compute the intersection between a segment and a plane.
   * \param[in] segmentP0 - Definition of the particular problem.
   * \param[in] segmentP1 - Definition of the particular problem.
   * \param[in] planeP0 - Definition of the particular problem.
   * \param[in] planeNormal - Definition of the particular problem.
   * \param[in] intersection - Definition of the particular problem.
   * \return If the intersection has has been successful.
   */
  bool SegmentIntersectsPlane(const su2double* segmentP0, const su2double* segmentP1, su2double variableP0,
                              su2double variableP1, const su2double* planeP0, const su2double* planeNormal,
                              su2double* intersection, su2double& variableInterp);

  /*!
   * \brief Ray Intersects Triangle (Moller and Trumbore algorithm)
   */
  bool RayIntersectsTriangle(const su2double orig[3], const su2double dir[3], const su2double vert0[3],
                             const su2double vert1[3], const su2double vert2[3], su2double* intersect);

  /*!
   * \brief Segment Intersects Triangle
   */
  bool SegmentIntersectsTriangle(su2double point0[3], const su2double point1[3], su2double vert0[3], su2double vert1[3],
                                 su2double vert2[3]);

  /*!
   * \brief Segment Intersects Line (for 2D FFD Intersection)
   */
  bool SegmentIntersectsLine(const su2double point0[2], const su2double point1[2], const su2double vert0[2],
                             const su2double vert1[2]);

  /*!
   * \brief Register the coordinates of the mesh nodes.
   */
  void RegisterCoordinates() const;

  /*!
   * \brief Update the multi-grid structure and the wall-distance.
   * \param geometryContainer - Geometrical definition.
   * \param config - Config
   */
  static void UpdateGeometry(CGeometry** geometryContainer, CConfig* config);

  /*!
   * \brief Update the multi-grid structure for the customized boundary conditions
   * \param geometryContainer - Geometrical definition.
   * \param config - Definition of the particular problem.
   */
  void UpdateCustomBoundaryConditions(CGeometry** geometryContainer, CConfig* config);

  /*!
   * \brief A virtual member.
   * \param config - Config
   */
  inline virtual void SetSensitivity(CConfig* config) {}

  /*!
   * \brief A virtual member.
   * \param config - Config
   */
  inline virtual void ReadUnorderedSensitivity(CConfig* config) {}

  /*!
   * \brief A virtual member.
   * \param iPoint - Point
   * \param iDim - Dimension
   */
  inline virtual su2double GetSensitivity(unsigned long iPoint, unsigned short iDim) const { return 0.0; }

  /*!
   * \brief A virtual member.
   * \param iPoint - Point
   * \param iDim - Dimension
   * \param val - Value of the sensitivity
   */
  inline virtual void SetSensitivity(unsigned long iPoint, unsigned short iDim, su2double val) {}

  /*!
   * \brief Get the average normal at a specific span for a given marker in the turbomachinery reference of frame.
   * \param[in] marker - marker value.
   * \param[in] span - span value.
   * \return The span-wise averaged turbo normal.
   */
  inline const su2double* GetAverageTurboNormal(unsigned short marker, unsigned short span) const {
    return averageTurboNormal[marker][span];
  }

  /*!
   * \brief Get the average normal at a specific span for a given marker.
   * \param[in] marker - marker value.
   * \param[in] span - span value.
   * \return The span-wise averaged normal.
   */
  inline const su2double* GetAverageNormal(unsigned short marker, unsigned short span) const {
    return averageNormal[marker][span];
  }

  /*!
   * \brief Get the value of the total area for each span.
   * \param[in] marker - marker value.
   * \param[in] span - span value.
   * \return The span-wise area.
   */
  inline su2double GetSpanArea(unsigned short marker, unsigned short span) const { return spanArea[marker][span]; }

  /*!
   * \brief Get the value of the total area for each span.
   * \param[in] marker - marker value.
   * \param[in] span - span value.
   * \return The span-wise averaged turbo normal.
   */
  inline su2double GetTurboRadius(unsigned short marker, unsigned short span) const {
    return turboRadius[marker][span];
  }

  /*!
   * \brief Get the value of the average tangential rotational velocity for each span.
   * \param[in] marker - marker value.
   * \param[in] span - span value.
   * \return The span-wise averaged tangential velocity.
   */
  inline su2double GetAverageTangGridVel(unsigned short marker, unsigned short span) const {
    return averageTangGridVel[marker][span];
  }

  /*!
   * \brief Get the value of the inflow tangential velocity at each span.
   * \param[in] marker - marker turbo-performance value.
   * \param[in] span - span value.
   * \return The span-wise inflow tangential velocity.
   */
  inline su2double GetTangGridVelIn(unsigned short marker, unsigned short span) const {
    return tangGridVelIn[marker][span];
  }

  /*!
   * \brief Get the value of the outflow tangential velocity at each span.
   * \param[in] marker - marker turbo-performance value.
   * \param[in] span - span value.
   * \return The span-wise outflow tangential velocity.
   */
  inline su2double GetTangGridVelOut(unsigned short marker, unsigned short span) const {
    return tangGridVelOut[marker][span];
  }

  /*!
   * \brief Get the value of the inflow area at each span.
   * \param[in] marker - marker turbo-performance value.
   * \param[in] span - span value.
   * \return The span-wise inflow area.
   */
  inline su2double GetSpanAreaIn(unsigned short marker, unsigned short span) const { return spanAreaIn[marker][span]; }

  /*!
   * \brief Get the value of the outflow area at each span.
   * \param[in] marker - marker turbo-performance value.
   * \param[in] span - span value.
   * \return The span-wise outflow area.
   */
  inline su2double GetSpanAreaOut(unsigned short marker, unsigned short span) const {
    return spanAreaOut[marker][span];
  }

  /*!
   * \brief Get the value of the inflow radius at each span.
   * \param[in] marker - marker turbo-performance value.
   * \param[in] span - span value.
   * \return The span-wise inflow radius.
   */
  inline su2double GetTurboRadiusIn(unsigned short marker, unsigned short span) const {
    return turboRadiusIn[marker][span];
  }

  /*!
   * \brief Get the value of the outflow radius at each span.
   * \param[in] marker - marker turbo-performance value.
   * \param[in] span - span value.
   * \return The span-wise outflow radius.
   */
  inline su2double GetTurboRadiusOut(unsigned short marker, unsigned short span) const {
    return turboRadiusOut[marker][span];
  }

  /*!
   * \brief Set the value of the inflow tangential velocity at each span.
   * \param[in] marker - marker turbo-performance value.
   * \param[in] span - span value.
   */
  inline void SetTangGridVelIn(su2double value, unsigned short marker, unsigned short span) {
    tangGridVelIn[marker][span] = value;
  }

  /*!
   * \brief Set the value of the outflow tangential velocity at each span.
   * \param[in] marker - marker turbo-performance value.
   * \param[in] span - span value.
   */
  inline void SetTangGridVelOut(su2double value, unsigned short marker, unsigned short span) {
    tangGridVelOut[marker][span] = value;
  }

  /*!
   * \brief Set the value of the inflow area at each span.
   * \param[in] marker - marker turbo-performance value.
   * \param[in] span - span value.
   */
  inline void SetSpanAreaIn(su2double value, unsigned short marker, unsigned short span) {
    spanAreaIn[marker][span] = value;
  }

  /*!
   * \brief Set the value of the outflow area at each span.
   * \param[in] marker - marker turbo-performance value.
   * \param[in] span - span value.
   */
  inline void SetSpanAreaOut(su2double value, unsigned short marker, unsigned short span) {
    spanAreaOut[marker][span] = value;
  }

  /*!
   * \brief Set the value of the inflow radius at each span.
   * \param[in] marker - marker turbo-performance value.
   * \param[in] span - span value.
   */
  inline void SetTurboRadiusIn(su2double value, unsigned short marker, unsigned short span) {
    turboRadiusIn[marker][span] = value;
  }

  /*!
   * \brief Set the value of the outflow radius at each span.
   * \param[in] marker - marker turbo-performance value.
   * \param[in] span - span value.
   */
  inline void SetTurboRadiusOut(su2double value, unsigned short marker, unsigned short span) {
    turboRadiusOut[marker][span] = value;
  }

  /*!
   * \brief A total number of vertex independently from the MPI partions.
   * \param[in] marker - marker value.
   * \param[in] span - span value.
   */
  inline unsigned long GetnTotVertexSpan(unsigned short marker, unsigned short span) const {
    return nTotVertexSpan[marker][span];
  }

  /*!
   * \brief min angular pitch independently from the MPI partions.
   * \param[in] marker - marker value.
   * \param[in] span - span value.
   */
  inline su2double GetMinAngularCoord(unsigned short marker, unsigned short span) const {
    return minAngularCoord[marker][span];
  }

  /*!
   * \brief max angular pitch independently from the MPI partions.
   * \param[in] marker - marker value.
   * \param[in] span - span value.
   */
  inline su2double GetMaxAngularCoord(unsigned short marker, unsigned short span) const {
    return maxAngularCoord[marker][span];
  }

  /*!
   * \brief min Relatice angular coord independently from the MPI partions.
   * \param[in] marker - marker value.
   * \param[in] span - span value.
   */
  inline su2double GetMinRelAngularCoord(unsigned short marker, unsigned short span) const {
    return minRelAngularCoord[marker][span];
  }

  /*!
   * \brief Get the average grid velocity at a specific span for a given marker.
   * \param[in] marker - marker value.
   * \param[in] span - span value.
   */
  inline const su2double* GetAverageGridVel(unsigned short marker, unsigned short span) const {
    return averageGridVel[marker][span];
  }

  /*!
   * \brief Get the value of the customized temperature at a specified vertex on a specified marker.
   * \param[in] marker - Marker value
   * \param[in] valVertex - Boundary vertex value
   */
  inline su2double GetCustomBoundaryTemperature(unsigned short marker, unsigned long valVertex) const {
    return customBoundaryTemperature[marker][valVertex];
  }

  /*!
   * \brief Set the value of the customized temperature at a specified vertex on a specified marker.
   * \param[in] marker - Marker value
   * \param[in] valVertex - Boundary vertex value
   * \param[in] valCustomBoundaryTemperature - Value of the temperature.
   */
  inline void SetCustomBoundaryTemperature(unsigned short marker, unsigned long valVertex,
                                           su2double valCustomBoundaryTemperature) {
    customBoundaryTemperature[marker][valVertex] = valCustomBoundaryTemperature;
  }

  /*!
   * \brief Get the value of the customized normal heat flux at a specified vertex on a specified marker.
   * \param[in] marker - Marker value
   * \param[in] valVertex - Boundary vertex value
   */
  inline su2double GetCustomBoundaryHeatFlux(unsigned short marker, unsigned long valVertex) const {
    return customBoundaryHeatFlux[marker][valVertex];
  }

  /*!
   * \brief Set the value of the customized normal heat flux at a specified vertex on a specified marker.
   * \param[in] marker - Marker value
   * \param[in] valVertex - Boundary vertex value
   * \param[in] valCustomBoundaryHeatFlux - Value of the normal heat flux.
   */
  inline void SetCustomBoundaryHeatFlux(unsigned short marker, unsigned long valVertex,
                                        su2double valCustomBoundaryHeatFlux) {
    customBoundaryHeatFlux[marker][valVertex] = valCustomBoundaryHeatFlux;
  }

  /*!
   * \brief Set a representative wall value of the agglomerated control volumes on a particular boundary marker.
   * \param[in] fineGrid - Geometrical definition of the problem.
   * \param[in] marker - Index of the boundary marker.
   * \param[in] wallQuantity - Object with methods Get(iVertex_fine) and Set(iVertex_coarse, val).
   */
  template <class T>
  void SetMultiGridMarkerQuantity(const CGeometry* fineGrid, unsigned short marker, T& wallQuantity) {
    for (auto iVertex = 0ul; iVertex < nVertex[marker]; iVertex++) {
      const auto pointCoarse = vertex[marker][iVertex]->GetNode();

      if (!nodes->GetDomain(pointCoarse)) continue;

      su2double areaParent = 0.0;

      /*--- Compute area parent by taking into account only volumes that are on the marker. ---*/
      for (auto iChildren = 0u; iChildren < nodes->GetnChildrenCV(pointCoarse); iChildren++) {
        const auto pointFine = nodes->GetChildrenCV(pointCoarse, iChildren);
        const auto isVertex =
            fineGrid->nodes->GetDomain(pointFine) && (fineGrid->nodes->GetVertex(pointFine, marker) != -1);
        if (isVertex) {
          areaParent += fineGrid->nodes->GetVolume(pointFine);
        }
      }

      su2double quantityCoarse = 0.0;

      /*--- Loop again to average coarser value. ---*/
      for (auto iChildren = 0u; iChildren < nodes->GetnChildrenCV(pointCoarse); iChildren++) {
        const auto pointFine = nodes->GetChildrenCV(pointCoarse, iChildren);
        const auto isVertex =
            fineGrid->nodes->GetDomain(pointFine) && (fineGrid->nodes->GetVertex(pointFine, marker) != -1);
        if (isVertex) {
          const auto vertexFine = fineGrid->nodes->GetVertex(pointFine, marker);
          const auto areaChildren = fineGrid->nodes->GetVolume(pointFine);
          quantityCoarse += wallQuantity.Get(vertexFine) * areaChildren / areaParent;
        }
      }

      /*--- Set the value at the coarse level. ---*/
      wallQuantity.Set(iVertex, quantityCoarse);
    }
  }

  /*!
   * \brief Filter values given at the element CG by performing a weighted average over a radial neighbourhood.
   * \param[in] filterRadius - Parameter defining the size of the neighbourhood.
   * \param[in] kernels - Kernel types and respective parameter, size of vector defines number of filter recursions.
   * \param[in] searchLimit - Max degree of neighborhood considered for neighbor search, avoids excessive work in fine
   * regions. \param[in,out] values - On entry, the "raw" values, on exit, the filtered values.
   */
  void FilterValuesAtElementCG(const vector<su2double>& filterRadius,
                               const vector<pair<EnumFilterKernel, su2double>>& kernels,
                               const unsigned short searchLimit, su2double* values) const;

  /*!
   * \brief Build the global (entire mesh!) adjacency matrix for the elements in compressed format.
   *        Used by FilterValuesAtElementCG to search for geometrically close neighbours.
   * \param[out] neighbourStart - i'th position stores the start position in "neighbour_idx" for the immediate
   *             neighbours of global element "i". Size nElemDomain+1
   * \param[out] neighbourIdx - Global index of the neighbours, mush be NULL on entry and free'd by calling function.
   */
  void GetGlobalElementAdjacencyMatrix(vector<unsigned long>& neighbourStart, long*& neighbourIdx) const;

  /*!
   * \brief Get the neighbours of the global element in the first position of "neighbours" that are within "radius" of
   * it. \param[in] iElemGlobal - Element of interest. \param[in] radius - Parameter defining the size of the
   * neighbourhood. \param[in] searchLimit - Maximum "logical radius" to consider, limits cost in refined regions, use
   * 0 for unlimited. \param[in] neighbourStart - See GetGlobalElementAdjacencyMatrix. \param[in] neighbourIdx - See
   * GetGlobalElementAdjacencyMatrix. \param[in] cgElem - Global element centroid coordinates in row major format
   * {x0,y0,x1,y1,...}. Size nDim*nElemDomain. \param[in,out] neighbours - The neighbours of iElem_global.
   * \param[in,out] isNeighbor - Working vector of size nElemGlobal, MUST be all false on entry (if so, on exit it will
   * be the same). \return true if the search was successful, i.e. not limited.
   */
  bool GetRadialNeighbourhood(const unsigned long iElemGlobal, const passivedouble radius, size_t searchLimit,
                              const vector<unsigned long>& neighbourStart, const long* neighbourIdx,
                              const su2double* cgElem, vector<long>& neighbours, vector<bool>& isNeighbor) const;

  /*!
   * \brief Compute and store the volume of the primal elements.
   */
  void SetElemVolume();

  /*!
   * \brief Set the multigrid index for the current geometry object.
   * \param[in] iMesh - Multigrid index for current geometry object.
   */
  inline void SetMGLevel(unsigned short iMesh) { mgLevel = iMesh; }

  /*!
   * \brief Get the multigrid index for the current geometry object.
   * \return Multigrid index for current geometry object.
   */
  inline unsigned short GetMGLevel() const { return mgLevel; }

  /*!
   * \brief A virtual member.
   * \param config - Config
   */
  inline virtual void ComputeMeshQualityStatistics(const CConfig* config) {}

  /*!
   * \brief Color multigrid levels for visualization.
   * \param nMGLevels - Number of levels
   * \param geometry - The levels
   */
  void ColorMGLevels(unsigned short nMGLevels, const CGeometry* const* geometry);

  /*!
   * \brief Get the sparse pattern of "type" with given level of fill.
   * \note This method builds the pattern if that has not been done yet.
   * \param[in] type - Finite volume or finite element.
   * \param[in] fillLvl - Level of fill of the pattern.
   * \return Reference to the sparse pattern.
   */
  const LDUSparsePattern& GetSparsePattern(ConnectivityType type, unsigned long fillLvl = 0);

  /*!
   * \brief Get the bijective map from L-entry indices to U-entry indices of their transposes.
   * \note Requires symmetric pattern. Builds both LU transpose maps if not already built.
   * \param[in] type - Finite volume or finite element.
   * \return Reference to the l_to_u map.
   */
  const su2vector<su2uint>& GetLToUTransposeSparsePatternMap(ConnectivityType type);

  /*!
   * \brief Get the bijective map from U-entry indices to L-entry indices of their transposes.
   * \note Requires symmetric pattern. Builds both LU transpose maps if not already built.
   * \param[in] type - Finite volume or finite element.
   * \return Reference to the u_to_l map.
   */
  const su2vector<su2uint>& GetUToLTransposeSparsePatternMap(ConnectivityType type);

  /*!
   * \brief Get the edge coloring.
   * \note This method computes the coloring if that has not been done yet.
   * \note Can be instructed to determine and use the maximum edge color group size between 1 and
   * CGeometry::edgeColorGroupSize that yields a coloring that is at least as efficient as #COLORING_EFF_THRESH.
   * \param[out] efficiency - optional output of the coloring efficiency.
   * \param[in] maximizeEdgeColorGroupSize - use the maximum edge color group size that gives an efficient coloring.
   * \return Reference to the coloring.
   */
  const CCompressedSparsePatternUL& GetEdgeColoring(su2double* efficiency = nullptr,
                                                    bool maximizeEdgeColorGroupSize = false);

  /*!
   * \brief Force the natural (sequential) edge coloring.
   */
  void SetNaturalEdgeColoring();

  /*!
   * \brief Get the group size used in edge coloring.
   * \return Group size.
   */
  inline unsigned long GetEdgeColorGroupSize() const { return edgeColorGroupSize; }

  /*!
   * \brief Get the element coloring.
   * \note This method computes the coloring if that has not been done yet.
   * \param[out] efficiency - optional output of the coloring efficiency.
   * \return Reference to the coloring.
   */
  const CCompressedSparsePatternUL& GetElementColoring(su2double* efficiency = nullptr);

  /*!
   * \brief Force the natural (sequential) element coloring.
   */
  void SetNaturalElementColoring();

  /*!
   * \brief Get the group size used in element coloring.
   * \return Group size.
   */
  inline unsigned long GetElementColorGroupSize() const { return elemColorGroupSize; }

  /*!
   * \brief Get the linelet definition, this function computes the linelets if that has not been done yet.
   */
  const CLineletInfo& GetLineletInfo(const CConfig* config) const;

  /*!
   * \brief Compute an ADT including the coordinates of all viscous markers
   * \param[in] config - Definition of the particular problem.
   * \return pointer to the ADT
   */
  virtual std::unique_ptr<CADTElemClass> ComputeViscousWallADT(const CConfig* config) const { return nullptr; }

  /*!
   * \brief Reduce the wall distance based on an previously constructed ADT.
   * \details The ADT might belong to another zone, giving rise to lower wall distances
   * than those already stored.
   * \param[in] wallADT - The ADT to reduce the wall distance
   * \param[in] config - Config of this geometry (not the ADT zone's geometry)
   * \param[in] iZone - Zone whose markers made the ADT
   */
  virtual void SetWallDistance(CADTElemClass* wallADT, const CConfig* config,
                               unsigned short iZone = numeric_limits<unsigned short>::max()) {}

  /*!
   * \brief Set wall distances a specific value
   *  \param[in] val - new value for the wall distance at all points.
   */
  virtual void SetWallDistance(su2double val) {}

  /*!
   * \brief Compute the distances to the closest vertex on viscous walls over the entire domain
   * \param[in] configContainer - Definition of the particular problem.
   * \param[in] geometryContainer - Geometrical definition of the problem.
   */
  static void ComputeWallDistance(const CConfig* const* configContainer, CGeometry**** geometryContainer,
                                  const int recordZone = -1);

  /*!
   * \brief Set the amount of nonconvex elements in the mesh.
   * \param[in] nonconvexElems - amount of nonconvex elements in the mesh
   */
  void SetnNonconvexElements(unsigned long nonconvexElems) { nNonconvexElements = nonconvexElems; }

  /*!
   * \brief Get the amount of nonconvex elements in the mesh.
   * \param[out] nNonconvexElements- amount of nonconvex elements in the mesh
   */
  unsigned long GetnNonconvexElements() const { return nNonconvexElements; }

  /*!
   * \brief For streamwise periodicity, find & store a unique reference node on the designated periodic inlet.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void FindUniqueNodePeriodicBound(const CConfig* config) {}

  /*!
   * \brief Get a pointer to the reference node coordinate vector.
   * \return A pointer to the reference node coordinate vector.
   */
  inline virtual const su2double* GetStreamwisePeriodicRefNode() const { return nullptr; }
};
