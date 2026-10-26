/*!
 * \file CPoint.hpp
 * \brief Declaration of the point class that stores geometric and adjacency
 *        information for dual control volumes.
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

#include "../../containers/C2DContainer.hpp"
#include "../../containers/container_decorators.hpp"
#include "../../toolboxes/graph_toolbox.hpp"
#include <vector>
#include "../../toolboxes/ndflattener.hpp"

using namespace std;

class CConfig;
class CPhysicalGeometry;

/*!
 * \class CPoint
 * \brief Class for point definition (dual control volumes).
 * \author F. Palacios
 */
class CPoint {
 private:
  friend class CPhysicalGeometry;

  const unsigned long nDim = 0;

  su2vector<unsigned long> globalIndex; /*!< \brief Global index in the parallel simulation. */
  su2vector<unsigned long> color;       /*!< \brief Color of the point in the partitioning strategy. */

  CCompressedSparsePatternUL point; /*!< \brief Points surrounding the central node of the control volume. */
  CCompressedSparsePatternL edge;   /*!< \brief Edges that set up a control volume (same sparse structure as Point). */
  CCompressedSparsePatternL elem;   /*!< \brief Elements that set up a control volume around a node. */
  vector<vector<long> > vertex; /*!< \brief Index of the vertex that correspond which the control volume (we need one
                                   for each marker in the same node). */

  su2activevector volume;         /*!< \brief Volume or Area of the control volume in 3D and 2D. */
  su2activevector volumeN;        /*!< \brief Volume at time n. */
  su2activevector volumeNM1;      /*!< \brief Volume at time n-1. */
  su2activevector volumeOld;      /*!< \brief Old containers for Volume. */
  su2activevector volumeNOld;     /*!< \brief Old containers for Volume at time n. */
  su2activevector volumeNM1Old;   /*!< \brief Old containers for Volume at time n-1. */
  su2activevector periodicVolume; /*!< \brief Missing component of volume or area of a control volume on a periodic
                                      marker in 3D and 2D. */

  su2vector<bool> domain;   /*!< \brief Indicates if a point must be computed or belong to another boundary */
  su2vector<bool> boundary; /*!< \brief To see if a point belong to the boundary (including MPI). */
  su2vector<bool>
      physicalBoundary; /*!< \brief To see if a point belong to the physical boundary (without includin MPI). */
  su2vector<bool>
      solidBoundary; /*!< \brief To see if a point belong to the physical boundary (without includin MPI). */
  su2vector<bool>
      viscousBoundary; /*!< \brief To see if a point belong to the physical boundary (without includin MPI). */
  su2vector<bool>
      periodicBoundary; /*!< \brief To see if a point belongs to a periodic boundary (without including MPI). */

  su2activematrix coord; /*!< \brief vector with the coordinates of the node. */
  su2activematrix
      coordOld; /*!< \brief Old coordinates vector for primal solution reloading for Disc.Adj. with dynamic grid. */
  su2activematrix coordN;  /*!< \brief Coordinates at time n for use with dynamic meshes. */
  su2activematrix coordN1; /*!< \brief Coordinates at time n-1 for use with dynamic meshes. */
  su2activematrix coordP1; /*!< \brief Coordinates at time n+1 for use with dynamic meshes. */

  su2activematrix gridVel;     /*!< \brief Velocity of the grid for dynamic mesh cases. */
  CVectorOfMatrix gridVelGrad; /*!< \brief Gradient of the grid velocity for dynamic meshes. */

  su2vector<unsigned long> parentCV;     /*!< \brief Index of the parent control volume in the agglomeration process. */
  su2vector<unsigned short> nChildrenCV; /*!< \brief Number of children in the agglomeration process. */
  vector<vector<unsigned long> >
      childrenCV; /*!< \brief Index of the children control volumes in the agglomeration process. */
  su2vector<bool> agglomerateIndirect; /*!< \brief This flag indicates if the indirect points can be agglomerated. */
  su2vector<bool> agglomerate;         /*!< \brief This flag indicates if the element has been agglomerated. */

  su2vector<unsigned short> nNeighbor; /*!< \brief Number of neighbors, needed by some numerical methods. */

  /*--- Closest element on a viscous wall, and distance to it. ---*/
  su2activevector wallDistance;              /*!< \brief Distance to the nearest wall. */
  su2vector<int> closestWallRank;            /*!< \brief Rank of process holding the closest wall element. */
  su2vector<unsigned short> closestWallZone; /*!< \brief Zone index of closest wall element. */
  su2vector<unsigned short>
      closestWallMarker; /*!< \brief Marker index of closest wall element, for given rank and zone index. */
  su2vector<unsigned long>
      closestWallElem; /*!< \brief Element index of closest wall element, for givenrank, zone and marker index. */

  su2activevector sharpEdgeDistance; /*!< \brief Distance to a sharp edge. */
  su2activevector curvature;         /*!< \brief Value of the surface curvature (SU2_GEO). */
  su2activevector maxLength;         /*!< \brief The maximum cell-center to cell-center length. */
  su2activevector roughnessHeight;   /*!< \brief Roughness of the nearest wall. */

  su2matrix<AD::Identifier>
      adInputIndex; /*!< \brief Indices of Coord variables in the adjoint vector before solver iteration. */
  su2matrix<AD::Identifier>
      adOutputIndex; /*!< \brief Indices of Coord variables in the adjoint vector after solver iteration. */

  /*!
   * \brief Allocate fields required by the minimal constructor.
   */
  void MinimalAllocation(unsigned long npoint);

 public:
  /*!
   * \brief "Full" constructor of the class.
   * \param[in] npoint - Number of points (dual volumes) in the problem.
   * \param[in] ndim - Number of spatial dimensions of the problem.
   * \param[in] imesh - Index of the grid allocating the points.
   * \param[in] config - Definition of the particular problem.
   */
  CPoint(unsigned long npoint, unsigned long ndim, unsigned short imesh, const CConfig* config);

  /*!
   * \brief Minimal constructor, only allocates the structures required to read and partition a mesh file.
   * \param[in] npoint - Number of points (dual volumes) in the problem.
   * \param[in] ndim - Number of spatial dimensions of the problem.
   */
  CPoint(unsigned long npoint, unsigned long ndim);

  /*!
   * \brief Default construction is not allowed.
   */
  CPoint() = delete;

  /*!
   * \brief Allocate the variables not covered by the minimal constructor.
   */
  void FullAllocation(unsigned short imesh, const CConfig* config);

  /*!
   * \brief Get the coordinates dor the control volume.
   * \param[in] iPoint - Index of the point.
   * \param[in] iDim - Number of dimensions of the problem.
   * \return Coordinate that correspond with <i>iDim</i>.
   */
  inline su2double GetCoord(unsigned long iPoint, unsigned long iDim) const { return coord(iPoint, iDim); }

  /*!
   * \brief Get the coordinates of the control volume.
   * \param[in] iPoint - Index of the point.
   * \return pointer to the coordinate of the point.
   */
  inline su2double* GetCoord(unsigned long iPoint) { return coord[iPoint]; }

  /*!
   * \brief Get the entire matrix of coordinates of the control volumes.
   */
  inline const su2activematrix& GetCoord() const { return coord; }

  /*!
   * \brief Set the coordinates for the control volume.
   * \param[in] iPoint - Index of the point.
   * \param[in] iDim - Position to store the coordinate.
   * \param[in] valCoord - Coordinate for iDim.
   */
  inline void SetCoord(unsigned long iPoint, unsigned long iDim, su2double valCoord) { coord(iPoint, iDim) = valCoord; }

  /*!
   * \brief Set the coordinates for the control volume.
   * \param[in] iPoint - Index of the point.
   * \param[in] iDim - Position to store the coordinate.
   * \param[in] valCoord - Coordinate for iDim.
   */
  inline void AddCoord(unsigned long iPoint, unsigned long iDim, su2double valCoord) {
    coord(iPoint, iDim) += valCoord;
  }

  /*!
   * \brief Set the point coordinates.
   * \param[in] iPoint - Index of the point.
   * \param[in] valCoord - Coordinate of the point.
   */
  inline void SetCoord(unsigned long iPoint, const su2double* valCoord) {
    for (unsigned long iDim = 0; iDim < nDim; iDim++) coord(iPoint, iDim) = valCoord[iDim];
  }

  /*!
   * \brief Set the elements that are connected to each point.
   * \param[in] elemsMatrix - List of lists with the neighbor points connected to each point.
   */
  void SetElems(const vector<vector<long> >& elemsMatrix);

  /*!
   * \brief Reset the elements of a control volume.
   */
  inline void ResetElems() { elem = CCompressedSparsePatternL(); }

  /*!
   * \brief Get the number of elements that compose the control volume.
   * \param[in] iPoint - Index of the point.
   * \return Number of elements that compose the control volume.
   */
  inline unsigned short GetnElem(unsigned long iPoint) const { return elem.GetNumNonZeros(iPoint); }

  /*!
   * \brief Get all the elements that compose the control volume.
   * \param[in] iPoint - Index of the point.
   * \param[in] nelem - Position where the element is stored.
   * \return Index of the element.
   */
  inline unsigned long GetElem(unsigned long iPoint, unsigned long nelem) const {
    return elem.GetInnerIdx(iPoint, nelem);
  }

  /*!
   * \brief Get inner iterator to loop over neighbor elements.
   */
  inline CCompressedSparsePatternL::CInnerIter GetElems(unsigned long iPoint) const {
    return elem.GetInnerIter(iPoint);
  }

  /*!
   * \brief Set the points that compose the control volume.
   * \param[in] pointsMatrix - List of lists with the neighbor points connected to each point.
   */
  void SetPoints(const vector<vector<unsigned long> >& pointsMatrix);

  /*!
   * \brief Get the entire point adjacency information in compressed format (CSR).
   */
  const CCompressedSparsePatternUL& GetPoints() const { return point; }

  /*!
   * \brief Reset the points that compose the control volume.
   */
  inline void ResetPoints() {
    point = CCompressedSparsePatternUL();
    edge = CCompressedSparsePatternL();
  }

  /*!
   * \brief Get the number of points that compose the control volume.
   * \param[in] iPoint - Index of the point.
   * \return Number of points that compose the control volume.
   */
  inline unsigned short GetnPoint(unsigned long iPoint) const { return point.GetNumNonZeros(iPoint); }

  /*!
   * \brief Get all the points that compose the control volume.
   * \param[in] iPoint - Index of the point.
   * \param[in] point - Position where the point is stored.
   * \return Index of the point.
   */
  inline unsigned long GetPoint(unsigned long iPoint, unsigned long npoint) const {
    return point.GetInnerIdx(iPoint, npoint);
  }

  /*!
   * \brief Get inner iterator to loop over neighbor points.
   */
  inline CCompressedSparsePatternUL::CInnerIter GetPoints(unsigned long iPoint) const {
    return point.GetInnerIter(iPoint);
  }

  /*!
   * \brief Set the edges that compose the control volume.
   * \param[in] iPoint - Index of the point.
   * \param[in] iedge - Edge to be added.
   * \param[in] nedge - Position in which is going to be stored the edge for each control volume.
   */
  inline void SetEdge(unsigned long iPoint, long iedge, unsigned long nedge) {
    edge.GetInnerIdx(iPoint, nedge) = iedge;
  }

  /*!
   * \brief Get all the edges that compose the control volume.
   * \param[in] iPoint - Index of the point.
   * \param[in] nedge - Position where the edge is stored.
   * \return Index of the edge.
   */
  inline long GetEdge(unsigned long iPoint, unsigned long nedge) const { return edge.GetInnerIdx(iPoint, nedge); }

  /*!
   * \brief Get inner iterator to loop over neighbor edges.
   */
  inline CCompressedSparsePatternL::CInnerIter GetEdges(unsigned long iPoint) const {
    return edge.GetInnerIter(iPoint);
  }

  /*!
   * \brief Set the boundary vertex that compose the control volume.
   * \param[in] iPoint - Index of the point.
   * \param[in] iVertex - Vertex to be added.
   * \param[in] iMarker - Marker of the vertex to be added (position where is going to be stored).
   */
  inline void SetVertex(unsigned long iPoint, long iVertex, unsigned long iMarker) {
    if (boundary(iPoint)) vertex[iPoint][iMarker] = iVertex;
  }

  /*!
   * \brief Get the vertex that compose the control volume for a marker.
   * \param[in] iPoint - Index of the point.
   * \param[in] iMarker - Position where the vertex is stored.
   * \return Index of the vertex.
   */
  inline long GetVertex(unsigned long iPoint, unsigned long iMarker) const {
    if (boundary(iPoint)) return vertex[iPoint][iMarker];
    return -1;
  }

  /*!
   * \brief Set if a point belong to the boundary.
   * \param[in] iPoint - Index of the point.
   * \note It also create the structure to store the vertex.
   * \param[in] nMarker - Max number of marker.
   */
  inline void SetBoundary(unsigned long iPoint, unsigned short nMarker) {
    if (!boundary(iPoint)) vertex[iPoint].resize(nMarker, -1);
    boundary(iPoint) = true;
  }

  /*!
   * \brief Reset the boundary of a control volume.
   * \param[in] iPoint - Index of the point.
   */
  inline void ResetBoundary(unsigned long iPoint) {
    vertex[iPoint].clear();
    boundary(iPoint) = false;
  }

  /*!
   * \brief Mark the point as boundary.
   * \param[in] iPoint - Index of the point.
   * \param[in] valBoundary - <code>TRUE</code> if the point belong to the boundary; otherwise <code>FALSE</code>.
   */
  inline void SetBoundary(unsigned long iPoint, bool valBoundary) { boundary(iPoint) = valBoundary; }

  /*!
   * \brief Provides information about if a point belong to the boundaries.
   * \param[in] iPoint - Index of the point.
   * \return <code>TRUE</code> if the point belong to the boundary; otherwise <code>FALSE</code>.
   */
  inline bool GetBoundary(unsigned long iPoint) const { return boundary(iPoint); }

  /*!
   * \brief Set if a point belong to the boundary.
   * \param[in] iPoint - Index of the point.
   * \param[in] valBoundary - <code>TRUE</code> if the point belong to the physical boundary; otherwise
   * <code>FALSE</code>.
   */
  inline void SetPhysicalBoundary(unsigned long iPoint, bool valBoundary) { physicalBoundary(iPoint) = valBoundary; }

  /*!
   * \brief Provides information about if a point belong to the physical boundaries (without MPI).
   * \param[in] iPoint - Index of the point.
   * \return <code>TRUE</code> if the point belong to the boundary; otherwise <code>FALSE</code>.
   */
  inline bool GetPhysicalBoundary(unsigned long iPoint) const { return physicalBoundary(iPoint); }

  /*!
   * \brief Set if a point belong to the solid wall boundary.
   * \param[in] iPoint - Index of the point.
   * \param[in] valBoundary - <code>TRUE</code> if the point belong to the physical boundary; otherwise
   * <code>FALSE</code>.
   */
  inline void SetSolidBoundary(unsigned long iPoint, bool valBoundary) { solidBoundary(iPoint) = valBoundary; }

  /*!
   * \brief Provides information about if a point belong to the physical boundaries (without MPI).
   * \param[in] iPoint - Index of the point.
   * \return <code>TRUE</code> if the point belong to the boundary; otherwise <code>FALSE</code>.
   */
  inline bool GetSolidBoundary(unsigned long iPoint) const { return solidBoundary(iPoint); }

  /*!
   * \brief Set if a point belong to the boundary.
   * \param[in] iPoint - Index of the point.
   * \param[in] valBoundary - <code>TRUE</code> if the point belong to the physical boundary; otherwise
   * <code>FALSE</code>.
   */
  inline void SetViscousBoundary(unsigned long iPoint, bool valBoundary) { viscousBoundary(iPoint) = valBoundary; }

  /*!
   * \brief Provides information about if a point belong to the physical boundaries (without MPI).
   * \param[in] iPoint - Index of the point.
   * \return <code>TRUE</code> if the point belong to the boundary; otherwise <code>FALSE</code>.
   */
  inline bool GetViscousBoundary(unsigned long iPoint) const { return viscousBoundary(iPoint); }

  /*!
   * \brief Set if a point belongs to a periodic boundary.
   * \param[in] iPoint - Index of the point.
   * \param[in] valBoundary - <code>TRUE</code> if the point belongs to a periodic boundary; otherwise
   * <code>FALSE</code>.
   */
  inline void SetPeriodicBoundary(unsigned long iPoint, bool valBoundary) { periodicBoundary(iPoint) = valBoundary; }

  /*!
   * \brief Provides information about if a point belongs to a periodic boundary (without MPI).
   * \param[in] iPoint - Index of the point.
   * \return <code>TRUE</code> if the point belongs to a periodic boundary; otherwise <code>FALSE</code>.
   */
  inline bool GetPeriodicBoundary(unsigned long iPoint) const { return periodicBoundary(iPoint); }

  /*!
   * \brief For parallel computation, its indicates if a point must be computed or not.
   * \param[in] iPoint - Index of the point.
   * \param[in] valDomain - <code>TRUE</code> if the point belong to the domain; otherwise <code>FALSE</code>.
   */
  inline void SetDomain(unsigned long iPoint, bool valDomain) { domain(iPoint) = valDomain; }

  /*!
   * \brief For parallel computation, its indicates if a point must be computed or not.
   * \param[in] iPoint - Index of the point.
   * \return <code>TRUE</code> if the node belong to the physical domain; otherwise <code>FALSE</code>.
   */
  inline bool GetDomain(unsigned long iPoint) const { return domain(iPoint); }

  /*!
   * \brief Set a color to the point that comes from the grid partitioning.
   * \param[in] iPoint - Index of the point.
   * \note Each domain has a different color.
   * \param[in] valColor - Color of the point.
   */
  inline void SetColor(unsigned long iPoint, unsigned long valColor) { color(iPoint) = valColor; }

  /*!
   * \brief Get the color of a point, the color indicates to which subdomain the point belong to.
   * \param[in] iPoint - Index of the point.
   * \return Color of the point.
   */
  inline unsigned long GetColor(unsigned long iPoint) const { return color(iPoint); }

  /*!
   * \brief Set the global index in a parallel computation.
   * \param[in] iPoint - Index of the point.
   * \return Global index in a parallel computation.
   */
  inline void SetGlobalIndex(unsigned long iPoint, unsigned long globalindex) { globalIndex(iPoint) = globalindex; }

  /*!
   * \brief Get the global index in a parallel computation.
   * \param[in] iPoint - Index of the point.
   * \return Global index in a parallel computation.
   */
  inline unsigned long GetGlobalIndex(unsigned long iPoint) const { return globalIndex(iPoint); }

  /*!
   * \brief Set the number of neighbor (artificial dissipation).
   * \param[in] iPoint - Index of the point.
   * \param[in] nneighbor - Number of neighbors.
   */
  inline void SetnNeighbor(unsigned long iPoint, unsigned short nneighbor) { nNeighbor(iPoint) = nneighbor; }

  /*!
   * \brief Get the number of neighbor of a point.
   * \param[in] iPoint - Index of the point.
   * \return Number of neighbors.
   */
  inline unsigned short GetnNeighbor(unsigned long iPoint) const { return nNeighbor(iPoint); }

  /*!
   * \brief Set the value of the distance to the nearest wall.
   * \param[in] iPoint - Index of the point.
   * \param[in] distance - Value of the distance.
   * \param[in] rankID - Rank of process holding the closest wall element.
   * \param[in] zoneID - Zone index of closest wall element.
   * \param[in] markerID - Marker index of closest wall element.
   * \param[in] elemID - Element index of closest wall element.
   */
  inline void SetWallDistance(unsigned long iPoint, su2double distance, int rankID, unsigned short zoneID,
                              unsigned short markerID, unsigned long elemID) {
    wallDistance(iPoint) = distance;
    closestWallRank(iPoint) = rankID;
    closestWallZone(iPoint) = zoneID;
    closestWallMarker(iPoint) = markerID;
    closestWallElem(iPoint) = elemID;
  }
  inline void SetWallDistance(unsigned long iPoint, su2double distance) { wallDistance(iPoint) = distance; }

  /*!
   * \brief Get the value of the distance to the nearest wall.
   * \param[in] iPoint - Index of the point.
   * \return Value of the distance to the nearest wall.
   */
  inline su2double& GetWallDistance(unsigned long iPoint) { return wallDistance(iPoint); }
  inline const su2double& GetWallDistance(unsigned long iPoint) const { return wallDistance(iPoint); }

  /*!
   * \brief Set the value of the distance to the nearest wall.
   * \param[in] iPoint - Index of the point.
   * \param[in] distance - Value of the distance.
   */
  inline void SetRoughnessHeight(unsigned long iPoint, su2double roughheight) { roughnessHeight(iPoint) = roughheight; }

  /*!
   * \brief Get the value of the distance to the nearest wall.
   * \param[in] iPoint - Index of the point.
   * \return Value of the distance to the nearest wall.
   */
  inline su2double GetRoughnessHeight(unsigned long iPoint) const { return roughnessHeight(iPoint); }

  /*!
   * \brief Set the value of the distance to a sharp edge.
   * \param[in] iPoint - Index of the point.
   * \param[in] distance - Value of the distance.
   */
  inline void SetSharpEdgeDistance(unsigned long iPoint, su2double distance) { sharpEdgeDistance(iPoint) = distance; }

  /*!
   * \brief Get the value of the distance to a sharp edge
   * \param[in] iPoint - Index of the point.
   * \return Value of the distance to the nearest wall.
   */
  inline su2double& GetSharpEdgeDistance(unsigned long iPoint) { return sharpEdgeDistance(iPoint); }
  inline const su2double& GetSharpEdgeDistance(unsigned long iPoint) const { return sharpEdgeDistance(iPoint); }

  /*!
   * \brief Set the value of the curvature at a surface node.
   * \param[in] iPoint - Index of the point.
   * \param[in] valCurvature - Value of the curvature.
   */
  inline void SetCurvature(unsigned long iPoint, su2double valCurvature) { curvature(iPoint) = valCurvature; }

  /*!
   * \brief Get the value of the curvature at a surface node.
   * \param[in] iPoint - Index of the point.
   * \return Value of the curvature.
   */
  inline su2double GetCurvature(unsigned long iPoint) const { return curvature(iPoint); }

  /*!
   * \brief Set the max cell-center to cell-center length.
   * \param[in] iPoint - Index of the point.
   * \param[in] valMaxLength - Value of the max length
   */
  inline void SetMaxLength(unsigned long iPoint, su2double valMaxLength) { maxLength(iPoint) = valMaxLength; }

  /*!
   * \brief Get the maximum cell-center to cell-center length.
   * \param[in] iPoint - Index of the point.
   * \return The maximum cell-center to cell-center length.
   */
  inline su2double GetMaxLength(unsigned long iPoint) const { return maxLength(iPoint); }

  /*!
   * \brief Get area or volume of the control volume.
   * \param[in] iPoint - Index of the point.
   * \return Area or volume of the control volume.
   */
  inline su2double& GetVolume(unsigned long iPoint) { return volume(iPoint); }
  inline const su2double& GetVolume(unsigned long iPoint) const { return volume(iPoint); }

  /*!
   * \brief Set the volume of the control volume.
   * \param[in] iPoint - Index of the point.
   * \param[in] valVolume - Value of the volume.
   */
  inline void SetVolume(unsigned long iPoint, su2double valVolume) { volume(iPoint) = valVolume; }

  /*!
   * \brief Adds some area or volume of the CV.
   * \param[in] iPoint - Index of the point.
   * \param[in] valVolume - Local volume to be added to the total one.
   */
  inline void AddVolume(unsigned long iPoint, su2double valVolume) { volume(iPoint) += valVolume; }

  /*!
   * \brief Get the missing component of area or volume for a control volume on a periodic marker.
   * \param[in] iPoint - Index of the point.
   * \return Periodic component of area or volume for a control volume on a periodic marker.
   */
  inline su2double& GetPeriodicVolume(unsigned long iPoint) { return periodicVolume(iPoint); }
  inline const su2double& GetPeriodicVolume(unsigned long iPoint) const { return periodicVolume(iPoint); }

  /*!
   * \brief Set the missing component of area or volume for a control volume on a periodic marker.
   * \param[in] iPoint - Index of the point.
   * \param[in] valVolume - Value of the volume from the missing components of the CV on the periodic marker.
   */
  inline void SetPeriodicVolume(unsigned long iPoint, su2double valVolume) { periodicVolume(iPoint) = valVolume; }

  /*!
   * \brief Get the volume of the control volume at time n.
   * \param[in] iPoint - Index of the point.
   * \return Volume of the control volume at time n
   */
  inline su2double GetVolumeN(unsigned long iPoint) const { return volumeN(iPoint); }

  /*!
   * \brief Get the volume of the control volume at time n+1.
   * \param[in] iPoint - Index of the point.
   * \return Volume of the control volume at time n+1
   */
  inline su2double GetVolumeNM1(unsigned long iPoint) const { return volumeNM1(iPoint); }

  /*!
   * \brief Set the volume of the control volume at time n.
   */
  void SetVolumeN();

  /*!
   * \brief Set the volume of the control volume at time n-1.
   */
  void SetVolumeNM1();

  /*!
   * \brief Set the volume of the control volume at time n using n-1.
   */
  void SetVolumeNFromOldnM1();

  /*!
   * \brief Set the volume of the control volume at current time using time n.
   */
  void SetVolumeFromOldn();

  /*!
   * \brief Set the Volume to Volume_Old.
   */
  void SetVolumeOld();

  /*!
   * \brief Set the Volume_n to Volume_n_Old.
   */
  void SetVolumeNOld();

  /*!
   * \brief Set the Volume_nM1 to Volume_nM1_Old.
   */
  void SetVolumeNM1Old();

  /*!
   * \brief Set the parent control volume of an agglomerated control volume.
   * \param[in] iPoint - Index of the point.
   * \param[in] valParentCV - Index of the parent control volume.
   */
  inline void SetParentCV(unsigned long iPoint, unsigned long valParentCV) {
    parentCV(iPoint) = valParentCV;
    agglomerate(iPoint) = true;
  }

  /*!
   * \brief Set the children control volumes of an agglomerated control volume.
   * \param[in] iPoint - Index of the point.
   * \param[in] nchildrenCV - Number of children.
   * \param[in] valChildrenCV - Index of the children control volume.
   */
  inline void SetChildrenCV(unsigned long iPoint, unsigned long nchildrenCV, unsigned long valChildrenCV) {
    childrenCV[iPoint].resize(nchildrenCV + 1);
    childrenCV[iPoint][nchildrenCV] = valChildrenCV;
  }

  /*!
   * \brief Set all the children control volumes of an agglomerated control volume at once.
   * \param[in] iPoint - Index of the point.
   * \param[in] valChildrenCV - Indices of the children control volumes.
   */
  inline void SetChildrenCV(unsigned long iPoint, const vector<unsigned long>& valChildrenCV) {
    childrenCV[iPoint] = valChildrenCV;
  }

  /*!
   * \brief Get the parent control volume of an agglomerated control volume.
   * \param[in] iPoint - Index of the point.
   * \return Index of the parent control volume.
   */
  inline unsigned long GetParentCV(unsigned long iPoint) const { return parentCV(iPoint); }

  /*!
   * \brief Get the children control volume of an agglomerated control volume.
   * \param[in] iPoint - Index of the point.
   * \param[in] nchildrenCV - Number of the children.
   * \return Index of the parent control volume.
   */
  inline unsigned long GetChildrenCV(unsigned long iPoint, unsigned short nchildrenCV) const {
    return childrenCV[iPoint][nchildrenCV];
  }

  /*!
   * \brief Get the children control volumes of an agglomerated control volume. Only the first
   *        GetnChildren_CV entries are meaningful, the storage may be longer.
   * \param[in] iPoint - Index of the point.
   * \return Indices of the children control volumes.
   */
  inline const vector<unsigned long>& GetChildrenCV(unsigned long iPoint) const { return childrenCV[iPoint]; }

  /*!
   * \brief Get information about if a control volume has been agglomerated.
   * \param[in] iPoint - Index of the point.
   * \return <code>TRUE</code> if the point has been agglomerated; otherwise <code>FALSE</code>.
   */
  inline bool GetAgglomerate(unsigned long iPoint) const { return agglomerate(iPoint); }

  /*!
   * \brief Get information about if the indirect neighbors can be agglomerated.
   * \param[in] iPoint - Index of the point.
   * \return <code>TRUE</code> if the indirect neigbors can be agglomerated; otherwise <code>FALSE</code>.
   */
  inline bool GetAgglomerateIndirect(unsigned long iPoint) const { return agglomerateIndirect(iPoint); }

  /*!
   * \brief Set information about if the indirect neighbors can be agglomerated.
   * \param[in] iPoint - Index of the point.
   * \param[in] valAgglomerate - The indirect neigbors can be agglomerated.
   */
  inline void SetAgglomerateIndirect(unsigned long iPoint, bool valAgglomerate) {
    agglomerateIndirect(iPoint) = valAgglomerate;
  };

  /*!
   * \brief Get the number of children of an agglomerated control volume.
   * \param[in] iPoint - Index of the point.
   * \return Number of children control volume.
   */
  inline unsigned short GetnChildrenCV(unsigned long iPoint) const { return nChildrenCV(iPoint); }

  /*!
   * \brief Set the number of children of an agglomerated control volume.
   * \param[in] iPoint - Index of the point.
   * \param[in] nchildrenCV - Number of children of the control volume.
   */
  inline void SetnChildrenCV(unsigned long iPoint, unsigned short nchildrenCV) { nChildrenCV(iPoint) = nchildrenCV; }

  /*!
   * \brief Get the coordinates of the control volume at time n.
   * \param[in] iPoint - Index of the point.
   * \return Coordinates of the control volume at time n.
   */
  inline su2double* GetCoordN(unsigned long iPoint) { return coordN[iPoint]; }

  /*!
   * \brief Get the coordinates of the control volume at time n-1.
   * \param[in] iPoint - Index of the point.
   * \return Volume of the control volume at time n-1
   */
  inline su2double* GetCoordN1(unsigned long iPoint) { return coordN1[iPoint]; }

  /*!
   * \brief Get the coordinates of the control volume at time n+1.
   * \param[in] iPoint - Index of the point.
   * \return Volume of the control volume at time n+1
   */
  inline su2double* GetCoordP1(unsigned long iPoint) { return coordP1[iPoint]; }

  /*!
   * \brief Set the coordinates of the control volume at time n to the ones in <i>Coord</i>.
   */
  void SetCoordN();

  /*!
   * \brief Set the coordinates of the control volume at time n-1 to the ones in <i>Coord_n</i>.
   */
  void SetCoordN1();

  /*!
   * \brief Set the coordinates of the control volume at time n, for restart cases.
   * \param[in] iPoint - Index of the point.
   * \param[in] valCoord - Value of the grid coordinates at time n.
   */
  inline void SetCoordN(unsigned long iPoint, const su2double* valCoord) {
    for (unsigned long iDim = 0; iDim < nDim; iDim++) coordN(iPoint, iDim) = valCoord[iDim];
  }

  /*!
   * \brief Set the coordinates of the control volume at time n-1, for restart cases.
   * \param[in] iPoint - Index of the point.
   * \param[in] valCoord - Value of the grid coordinates at time n-1.
   */
  inline void SetCoordN1(unsigned long iPoint, const su2double* valCoord) {
    for (unsigned long iDim = 0; iDim < nDim; iDim++) coordN1(iPoint, iDim) = valCoord[iDim];
  }

  /*!
   * \brief Set the coordinates of the control volume at time n+1.
   * \param[in] iPoint - Index of the point.
   * \param[in] valCoord - Value of the grid coordinates at time n+1.
   */
  inline void SetCoordP1(unsigned long iPoint, const su2double* valCoord) {
    for (unsigned long iDim = 0; iDim < nDim; iDim++) coordP1(iPoint, iDim) = valCoord[iDim];
  }

  /*!
   * \brief Get the value of the old coordinates.
   * \param[in] iPoint - Index of the point.
   * \return Old coordinates at a point.
   */
  inline su2double* GetCoordOld(unsigned long iPoint) { return coordOld[iPoint]; }

  /*!
   * \brief Set the value of the vector <i>Coord_Old</i>.
   * \param[in] iPoint - Index of the point.
   * \param[in] valCoordOld - Value of the coordinates.
   */
  inline void SetCoordOld(unsigned long iPoint, const su2double* valCoordOld) {
    for (unsigned long iDim = 0; iDim < nDim; iDim++) coordOld(iPoint, iDim) = valCoordOld[iDim];
  }

  /*!
   * \brief Set the value of the vector <i>Coord_Old</i> to <i>Coord</i>.
   */
  void SetCoordOld();

  /*!
   * \brief Get the value of the grid velocity at the point.
   * \param[in] iPoint - Index of the point.
   * \return Grid velocity at the point.
   */
  inline su2double* GetGridVel(unsigned long iPoint) { return gridVel[iPoint]; }

  /*!
   * \brief Get the grid velocity matrix for the entire domain.
   */
  inline const su2activematrix& GetGridVel() const { return gridVel; }

  /*!
   * \brief Set the value of the grid velocity at the point.
   * \param[in] iPoint - Index of the point.
   * \param[in] iDim - Index of the coordinate.
   * \param[in] gridvel - Value of the grid velocity.
   */
  inline void SetGridVel(unsigned long iPoint, unsigned long iDim, su2double gridvel) {
    gridVel(iPoint, iDim) = gridvel;
  }

  /*!
   * \brief Set the value of the grid velocity at the point.
   * \param[in] iPoint - Index of the point.
   * \param[in] gridvel - Value of the grid velocity.
   */
  inline void SetGridVel(unsigned long iPoint, const su2double* gridvel) {
    for (unsigned long iDim = 0; iDim < nDim; iDim++) gridVel(iPoint, iDim) = gridvel[iDim];
  }

  /*!
   * \brief Get the grid velocity gradients for the entire domain.
   */
  inline CVectorOfMatrix& GetGridVelGrad() { return gridVelGrad; }

  /*!
   * \brief Get the value of the grid velocity gradient at the point.
   * \param[in] iPoint - Index of the point.
   * \return Grid velocity gradient at the point.
   */
  inline CMatrixView<const su2double> GetGridVelGrad(unsigned long iPoint) const { return gridVelGrad[iPoint]; }

  /*!
   * \brief Set the adjoint values of the (geometric) coordinates.
   * \param[in] iPoint - Index of the point.
   * \param[in] adjSol - Adjoint values of the Coord variables.
   */
  inline void SetAdjointSolution(unsigned long iPoint, const su2double* adjSol) {
    for (unsigned long iDim = 0; iDim < nDim; iDim++)
      AD::SetDerivative(adOutputIndex(iPoint, iDim), SU2_TYPE::GetValue(adjSol[iDim]));
  }

  /*!
   * \brief Get the adjoint values of the (geometric) coordinates.
   * \param[in] iPoint - Index of the point.
   * \param[in] iDim - Dimension.
   */
  inline su2double GetAdjointSolution(unsigned long iPoint, unsigned long iDim) const {
    return AD::GetDerivative(adInputIndex(iPoint, iDim));
  }

  /*!
   * \brief Register coordinates of a point.
   * \param[in] iPoint - Index of the point.
   * \param[in] input - Register as input or output.
   */
  inline void RegisterCoordinates(unsigned long iPoint, bool input) {
    for (unsigned long iDim = 0; iDim < nDim; iDim++) {
      if (input) {
        AD::RegisterInput(coord(iPoint, iDim));
        AD::SetIndex(adInputIndex(iPoint, iDim), coord(iPoint, iDim));
      } else {
        AD::RegisterOutput(coord(iPoint, iDim));
        AD::SetIndex(adOutputIndex(iPoint, iDim), coord(iPoint, iDim));
      }
    }
  }

  /*!
   * \brief Set wall roughnesses according to stored closest wall information.
   * \param[in] roughness - Mapping [rank][zone][marker] -> roughness
   */
  template <typename Roughness_type>
  void SetWallRoughness(Roughness_type const& roughness) {
    for (unsigned long iPoint = 0; iPoint < globalIndex.size(); ++iPoint) {
      auto rankID = closestWallRank[iPoint];
      auto zoneID = closestWallZone[iPoint];
      auto markerID = closestWallMarker[iPoint];
      if (rankID >= 0) {
        SetRoughnessHeight(iPoint, roughness[rankID][zoneID][markerID]);
      }
    }
  }
};
