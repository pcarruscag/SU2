/*!
 * \file CMultiGridGeometry.cpp
 * \brief Implementation of the multigrid geometry class.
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

#include "../../include/geometry/CMultiGridGeometry.hpp"
#include "../../include/geometry/CMultiGridQueue.hpp"
#include "../../include/toolboxes/printing_toolbox.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <map>
#include <sstream>
#include <utility>

namespace {

/*--- Euler wall nodes are not agglomerated where the surface turns by more than this, in
 *    degrees. ---*/
constexpr passivedouble EULER_WALL_MAX_CURVATURE = 45.0;

/*--- Fine points one coarse CV may hold: a quadrilateral in 2D, a hexahedron in 3D. ---*/
constexpr short int MaxAgglomSize(unsigned short nDim) { return (nDim == 2) ? 4 : 8; }

/*--- Equivalence-class id per entity for the set of physical markers it lies on: entities with the
 *    same set share an id, 0 means no marker. The pairs are consumed. ---*/
vector<unsigned long> MarkerSetClasses(unsigned long nEntity, vector<std::pair<unsigned long, unsigned short>>& pairs) {
  vector<unsigned long> classOfEntity(nEntity, 0);

  std::sort(pairs.begin(), pairs.end());
  pairs.erase(std::unique(pairs.begin(), pairs.end()), pairs.end());

  map<vector<unsigned short>, unsigned long> classOf;
  unsigned long nClass = 0;
  for (size_t i = 0; i < pairs.size();) {
    size_t j = i;
    vector<unsigned short> markerSet;
    while ((j < pairs.size()) && (pairs[j].first == pairs[i].first)) markerSet.push_back(pairs[j++].second);

    const auto res = classOf.emplace(std::move(markerSet), nClass + 1);
    if (res.second) nClass++;
    classOfEntity[pairs[i].first] = res.first->second;
    i = j;
  }
  return classOfEntity;
}

}  // namespace

CMultiGridGeometry::CMultiGridGeometry(CGeometry* fineGrid, CConfig* config, unsigned short iMesh) : CGeometry() {
  nDim = fineGrid->GetnDim();  // Write the number of dimensions of the coarse grid.

  const short int maxAgglomSize = MaxAgglomSize(nDim);

  /*--- Inherit boundary properties from fine grid ---*/
  boundIsStraight = fineGrid->boundIsStraight;

  /*--- Agglomeration Scheme II (Nishikawa, Diskin, Thomas)
        Create a queue system to do the agglomeration
   1st) More than two markers ---> Vertices (never agglomerate)
   2nd) Two markers ---> Edges (agglomerate if same BC, never agglomerate if different BC)
   3rd) One marker ---> Surface (always agglomerate)
   4th) No marker ---> Internal Volume (always agglomerate) ---*/

  /*--- Set a marker to indicate indirect agglomeration, for quads and hexs,
   i.e. consider up to neighbors of neighbors.
   For other levels this information is propagated down during their construction. ---*/

  if (iMesh == MESH_1) {
    for (auto iPoint = 0ul; iPoint < fineGrid->GetnPoint(); iPoint++)
      fineGrid->nodes->SetAgglomerateIndirect(iPoint, false);

    for (auto iElem = 0ul; iElem < fineGrid->GetnElem(); iElem++) {
      if ((fineGrid->elem[iElem]->GetVTKType() == HEXAHEDRON) ||
          (fineGrid->elem[iElem]->GetVTKType() == QUADRILATERAL)) {
        for (auto iNode = 0u; iNode < fineGrid->elem[iElem]->GetnNodes(); iNode++) {
          const auto iPoint = fineGrid->elem[iElem]->GetNode(iNode);
          fineGrid->nodes->SetAgglomerateIndirect(iPoint, true);
        }
      }
    }
  }

  /*--- Index of a coarse CV that does not exist, and of a fine point with no parent yet. ---*/
  constexpr auto noCv = std::numeric_limits<unsigned long>::max();

  /*--- Clear the parents the halo points were given when this fine grid was itself agglomerated.
   *    Everything below reads noCv as "not agglomerated on this rank". ---*/
  for (auto iPoint = fineGrid->GetnPointDomain(); iPoint < fineGrid->GetnPoint(); iPoint++)
    fineGrid->nodes->SetParentCV(iPoint, noCv);

  /*--- Create the coarse grid structure using as baseline the fine grid ---*/

  CMultiGridQueue MGQueue_InnerCV(fineGrid->GetnPoint());
  vector<unsigned long> suitableIndirectNeighbors;

  nodes = new CPoint(fineGrid->GetnPoint(), nDim, iMesh, config);

  unsigned long Index_CoarseCV = 0;

  /*--- Euler wall seeds taken and refused, per config file marker so the counts reduce over the
   *    ranks. A local marker index names a different boundary on each rank. ---*/
  vector<unsigned long> eulerTaken(config->GetnMarkerCfgFile(), 0);
  vector<unsigned long> eulerRefused(config->GetnMarkerCfgFile(), 0);
  vector<unsigned short> cfgMarker(fineGrid->GetnMarker(), 0);
  for (auto iMarker = 0u; iMarker < fineGrid->GetnMarker(); iMarker++)
    if (config->GetMarkerAllKindBC(iMarker) == EULER_WALL)
      cfgMarker[iMarker] = config->GetMarkerCfgFileTagBound(config->GetMarkerAllTagBound(iMarker));

  /*--- Points carrying a physical boundary condition. This does not include SEND_RECEIVE. ---*/
  vector<char> onPhysBoundary(fineGrid->GetnPoint(), 0);
  for (auto iMarker = 0u; iMarker < fineGrid->GetnMarker(); iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) == SEND_RECEIVE) continue;
    for (auto iVertex = 0ul; iVertex < fineGrid->GetnVertex(iMarker); iVertex++)
      onPhysBoundary[fineGrid->vertex[iMarker][iVertex]->GetNode()] = 1;
  }
  /*--- Nodes on a periodic marker. Periodic donor matching is rebuilt per level and pairs one
   *    coarse vertex per marker, so a coarse CV holding two of these would receive twice. ---*/
  vector<char> onPeriodic(fineGrid->GetnPoint(), 0);
  for (auto iMarker = 0u; iMarker < fineGrid->GetnMarker(); iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) != PERIODIC_BOUNDARY) continue;
    for (auto iVertex = 0ul; iVertex < fineGrid->GetnVertex(iMarker); iVertex++)
      onPeriodic[fineGrid->vertex[iMarker][iVertex]->GetNode()] = 1;
  }

  /*--- Nodes where two different boundary conditions meet.  ---*/
  const auto mixedBC = FindMixedBoundaryNodes(fineGrid, config);

  /*--- STEP 0: pave the domain with advancing fronts rising from the boundaries. The coarse CVs it
   *    creates occupy [firstLineCV, endLineCV). ---*/
  const auto firstLineCV = Index_CoarseCV;
  vector<unsigned long> neverGrewCV;
  if (config->GetMGOptions().mgImplicitLines) {
    levelReport =
        PaveAdvancingFronts(Index_CoarseCV, fineGrid, config, iMesh, mixedBC, onPhysBoundary, onPeriodic, neverGrewCV);
  }
  const auto endLineCV = Index_CoarseCV;

  /*--- STEP 1: The first step is the boundary agglomeration. ---*/
  for (auto iMarker = 0u; iMarker < fineGrid->GetnMarker(); iMarker++) {
    /*--- Skip periodic boundaries: do not agglomerate on periodic markers. ---*/
    if (config->GetMarkerAllKindBC(iMarker) == PERIODIC_BOUNDARY) continue;

    /*--- Skip SEND_RECEIVE markers, those points are left to the domain pass. ---*/
    if (config->GetMarkerAllKindBC(iMarker) == SEND_RECEIVE) continue;

    for (auto iVertex = 0ul; iVertex < fineGrid->GetnVertex(iMarker); iVertex++) {
      const auto iPoint = fineGrid->vertex[iMarker][iVertex]->GetNode();

      /*--- If the element has not been previously agglomerated and it
      belongs to this physical domain, and it meets the geometrical
      criteria, the agglomeration is studied. ---*/
      vector<short> markerSeed;

      if ((!fineGrid->nodes->GetAgglomerate(iPoint)) && (fineGrid->nodes->GetDomain(iPoint)) &&
          (GeometricalCheck(iPoint, fineGrid, config))) {
        unsigned short nChildren = 1;

        /*--- We set an index for the parent control volume, this
         also marks it as agglomerated. ---*/

        fineGrid->nodes->SetParentCV(iPoint, Index_CoarseCV);

        /*--- We add the seed point (child) to the parent control volume ---*/

        nodes->SetChildrenCV(Index_CoarseCV, 0, iPoint);
        bool agglomerateSeed = false;
        auto counter = 0;
        unsigned short copyMarker[2] = {};
        markerSeed.push_back(iMarker);

        /*--- For a particular point in the fine grid we save all the physical markers that are in
         that point.  ---*/

        for (auto jMarker = 0u; jMarker < fineGrid->GetnMarker(); jMarker++) {
          if (config->GetMarkerAllKindBC(jMarker) == SEND_RECEIVE) continue;
          if (fineGrid->nodes->GetVertex(iPoint, jMarker) != -1) {
            /*--- Count every physical marker, only the first two are read back. ---*/
            if (counter < 2) copyMarker[counter] = jMarker;
            counter++;

            if (jMarker != iMarker) {
              markerSeed.push_back(jMarker);
            }
          }
        }

        /*--- To agglomerate a vertex it must have only one physical bc.
         This can be improved. If there is only one marker, it is a good
         candidate for agglomeration ---*/

        /*--- 1 BC, so either an edge in 2D or the interior of a plane in 3D ---*/
        /*--- Valley -> Valley : conditionally allowed when both points are on the same marker. ---*/
        /*--- ! Note that in the case of MPI SEND_RECEIVE markers, we might need other conditions ---*/
        if (counter == 1) {
          // The seed/parent is one valley, so we set this part to true
          // if the child is on the same valley, we set it to true as well.
          agglomerateSeed = true;

          /*--- Euler walls: check curvature-based agglomeration criterion ---*/
          if (config->GetMarkerAllKindBC(markerSeed[0]) == EULER_WALL) {
            /*--- Allow agglomeration if marker is straight OR local curvature is small ---*/
            if (!boundIsStraight[markerSeed[0]]) {
              /*--- Compute local curvature at this point ---*/
              su2double localCurvature = ComputeLocalCurvature(fineGrid, iPoint, markerSeed[0]);
              if (localCurvature >= EULER_WALL_MAX_CURVATURE) {
                agglomerateSeed = false;  // High curvature: do not agglomerate
                eulerRefused[cfgMarker[markerSeed[0]]]++;
              } else {
                eulerTaken[cfgMarker[markerSeed[0]]]++;
              }
            } else {
              /*--- Straight wall: agglomerate ---*/
              eulerTaken[cfgMarker[markerSeed[0]]]++;
            }
          }
        }

        /*--- Two physical markers meet here. ---*/
        if (counter == 2) {
          /*--- In 2D that is a corner in the geometry, which is never agglomerated. ---*/
          if (nDim == 2) agglomerateSeed = false;
          /*--- In 3D, this is a ridge point (an edge where two surface markers meet). ---*/
          if (nDim == 3) agglomerateSeed = true;

          /*--- Euler walls: check curvature-based agglomeration criterion for both markers ---*/
          // only in 3d because in 2d it's a corner
          bool eulerWallRejectedHere = false;
          for (unsigned short i = 0; i < 2; i++) {
            if ((nDim == 3) && (config->GetMarkerAllKindBC(copyMarker[i]) == EULER_WALL)) {
              if (!boundIsStraight[copyMarker[i]]) {
                /*--- Compute local curvature at this point ---*/
                su2double localCurvature = ComputeLocalCurvature(fineGrid, iPoint, copyMarker[i]);
                if (localCurvature >= EULER_WALL_MAX_CURVATURE) {
                  agglomerateSeed = false;  // High curvature: do not agglomerate
                  eulerRefused[cfgMarker[copyMarker[i]]]++;
                  eulerWallRejectedHere = true;
                }
              }
              /*--- Track agglomeration if not rejected ---*/
              if (agglomerateSeed && !eulerWallRejectedHere) {
                eulerTaken[cfgMarker[copyMarker[i]]]++;
              }
            }
          }
        }

        /*--- If there are more than 2 markers, the aglomeration will be discarded ---*/

        if (counter > 2) agglomerateSeed = false;

        /*--- ...and so is a node where two markers of different type meet, in any dimension. ---*/
        if (mixedBC[iPoint]) agglomerateSeed = false;

        /*--- If the seed (parent) can be agglomerated, we try to agglomerate connected childs to the parent ---*/
        /*--- Note that in 2D we allow a maximum of 4 nodes to be agglomerated ---*/

        if (agglomerateSeed) {
          /*--- Now we do a sweep over all the nodes that surround the seed point ---*/

          for (auto cvPoint : fineGrid->nodes->GetPoints(iPoint)) {
            /*--- The new point can be agglomerated ---*/

            if (SetBoundAgglomeration(cvPoint, markerSeed, fineGrid, config, mixedBC)) {
              /*--- We set the value of the parent ---*/

              fineGrid->nodes->SetParentCV(cvPoint, Index_CoarseCV);

              /*--- We set the value of the child ---*/

              nodes->SetChildrenCV(Index_CoarseCV, nChildren, cvPoint);
              nChildren++;
              /*--- In 2D, we agglomerate exactly 2 nodes if the nodes are on the line edge. ---*/
              if ((nDim == 2) && (counter == 1)) break;
              /*--- In 3D, we agglomerate exactly 2 nodes if the nodes are on the surface edge. ---*/
              if ((nDim == 3) && (counter == 2)) break;
              /*--- Apply maxAgglomSize limit for 3D internal boundary face nodes (counter==1 in 3D). ---*/
              if (nChildren >= maxAgglomSize) break;
            }
          }

          /*--- Indirect neighbors only for 3D faces.  ---*/
          if ((nDim == 3) && (nChildren < maxAgglomSize)) {
            suitableIndirectNeighbors.clear();

            if (fineGrid->nodes->GetAgglomerateIndirect(iPoint))
              SetSuitableNeighbors(suitableIndirectNeighbors, iPoint, fineGrid);

            /*--- Now we do a sweep over all the indirect nodes that can be added ---*/

            for (auto cvPoint : suitableIndirectNeighbors) {
              /*--- The new point can be agglomerated ---*/

              if (SetBoundAgglomeration(cvPoint, markerSeed, fineGrid, config, mixedBC)) {
                /*--- We set the value of the parent ---*/

                fineGrid->nodes->SetParentCV(cvPoint, Index_CoarseCV);

                /*--- We set the indirect agglomeration information of the corse point
                based on its children in the fine grid. ---*/

                if (fineGrid->nodes->GetAgglomerateIndirect(cvPoint))
                  nodes->SetAgglomerateIndirect(Index_CoarseCV, true);

                /*--- We set the value of the child ---*/

                nodes->SetChildrenCV(Index_CoarseCV, nChildren, cvPoint);
                nChildren++;
                /*--- Apply maxAgglomSize limit for 3D internal boundary face nodes. ---*/
                if (nChildren >= maxAgglomSize) break;
              }
            }
          }
        }

        /*--- Update the number of children of the coarse control volume. ---*/

        nodes->SetnChildrenCV(Index_CoarseCV, nChildren);
        Index_CoarseCV++;
      }
    }
  }

  /*--- Do not agglomerate any leftover node with more than one physical boundary condition,
   i.e. make one coarse CV with a single child. ---*/

  for (auto iMarker = 0u; iMarker < fineGrid->GetnMarker(); iMarker++) {
    /*--- As in STEP 1, a SEND_RECEIVE marker does not make a point a boundary point. ---*/
    if (config->GetMarkerAllKindBC(iMarker) == SEND_RECEIVE) continue;

    for (auto iVertex = 0ul; iVertex < fineGrid->GetnVertex(iMarker); iVertex++) {
      const auto iPoint = fineGrid->vertex[iMarker][iVertex]->GetNode();

      if ((!fineGrid->nodes->GetAgglomerate(iPoint)) && (fineGrid->nodes->GetDomain(iPoint))) {
        fineGrid->nodes->SetParentCV(iPoint, Index_CoarseCV);
        nodes->SetChildrenCV(Index_CoarseCV, 0, iPoint);
        nodes->SetnChildrenCV(Index_CoarseCV, 1);
        Index_CoarseCV++;
      }
    }
  }

  /*--- Update the queue with the results from the boundary agglomeration ---*/

  for (auto iPoint = 0ul; iPoint < fineGrid->GetnPoint(); iPoint++) {
    if (fineGrid->nodes->GetAgglomerate(iPoint)) {
      MGQueue_InnerCV.RemoveCV(iPoint);

    } else {
      /*--- Count the number of agglomerated neighbors, and modify the queue,
       Points with more agglomerated neighbors are processed first. ---*/

      short priority = 0;
      for (auto jPoint : fineGrid->nodes->GetPoints(iPoint)) {
        priority += fineGrid->nodes->GetAgglomerate(jPoint);
      }
      MGQueue_InnerCV.MoveCV(iPoint, priority);
    }
  }

  /*--- STEP 2: Agglomerate the domain points. A seed grows one node at a time, taking the candidate
   *    that shares the most edges with the current members. ---*/
  vector<char> inCV(fineGrid->GetnPoint(), 0);
  vector<char> isCandidate(fineGrid->GetnPoint(), 0);
  vector<unsigned long> members, candidates;
  members.reserve(maxAgglomSize);

  /*--- A local frame at the seed: up to nDim of its incident edges, as mutually orthogonal as
   *    possible, each with its own length. ---*/
  vector<std::array<su2double, MAXNDIM>> frameDir, edgeDir;
  vector<su2double> frameLen, edgeLen;
  vector<char> edgeUsed;

  auto iteration = 0ul;
  while (!MGQueue_InnerCV.EmptyQueue() && (iteration < fineGrid->GetnPoint())) {
    const auto iPoint = MGQueue_InnerCV.NextCV();
    iteration++;

    /*--- If the element has not been previously agglomerated, belongs to the physical domain,
     and satisfies several geometrical criteria then the seed CV is accepted for agglomeration. ---*/

    if ((!fineGrid->nodes->GetAgglomerate(iPoint)) && (fineGrid->nodes->GetDomain(iPoint)) &&
        (GeometricalCheck(iPoint, fineGrid, config))) {
      members.clear();
      candidates.clear();
      unsigned short nChildren = 0;

      /*--- Take a node into the CV and let the frontier grow with it. ---*/
      auto addMember = [&](unsigned long cvPoint) {
        fineGrid->nodes->SetParentCV(cvPoint, Index_CoarseCV);
        nodes->SetChildrenCV(Index_CoarseCV, nChildren, cvPoint);
        nChildren++;

        if (fineGrid->nodes->GetAgglomerateIndirect(cvPoint)) nodes->SetAgglomerateIndirect(Index_CoarseCV, true);

        /*--- Remove it from the queue and raise the priority of its neighbours. ---*/
        MGQueue_InnerCV.Update(cvPoint, fineGrid);

        members.push_back(cvPoint);
        inCV[cvPoint] = 1;

        for (auto jPoint : fineGrid->nodes->GetPoints(cvPoint)) {
          if (inCV[jPoint] || isCandidate[jPoint]) continue;
          if (fineGrid->nodes->GetAgglomerate(jPoint) || !fineGrid->nodes->GetDomain(jPoint)) continue;
          if (!GeometricalCheck(jPoint, fineGrid, config)) continue;
          isCandidate[jPoint] = 1;
          candidates.push_back(jPoint);
        }
      };

      addMember(iPoint);

      edgeDir.clear();
      edgeLen.clear();
      su2double seedShortest = std::numeric_limits<su2double>::max();
      for (auto jPoint : fineGrid->nodes->GetPoints(iPoint)) {
        su2double e[MAXNDIM] = {0.0};
        GeometryToolbox::Distance(nDim, fineGrid->nodes->GetCoord(jPoint), fineGrid->nodes->GetCoord(iPoint), e);
        const su2double len = GeometryToolbox::Norm(nDim, e);
        if (len <= 0.0) continue;
        std::array<su2double, MAXNDIM> u{};
        for (unsigned short d = 0; d < nDim; ++d) u[d] = e[d] / len;
        edgeDir.push_back(u);
        edgeLen.push_back(len);
        seedShortest = std::min(seedShortest, len);
      }
      /*--- A seed with no usable edge cannot be measured against anything, leave the scale at one. ---*/
      if (seedShortest == std::numeric_limits<su2double>::max()) seedShortest = 1.0;

      /*--- The shortest edge goes in first, the rest in order of how orthogonal they are to what is
       *    already in the frame. ---*/
      frameDir.clear();
      frameLen.clear();
      edgeUsed.assign(edgeDir.size(), 0);
      while (frameDir.size() < nDim) {
        long pick = -1;
        su2double bestScore = -1.0;
        for (size_t i = 0; i < edgeDir.size(); ++i) {
          if (edgeUsed[i]) continue;
          su2double score;
          if (frameDir.empty()) {
            score = 1.0 / edgeLen[i];
          } else {
            score = 2.0;
            for (const auto& f : frameDir) {
              su2double a = 0.0;
              for (unsigned short d = 0; d < nDim; ++d) a += f[d] * edgeDir[i][d];
              score = std::min(score, 1.0 - fabs(a));
            }
          }
          if (score > bestScore) {
            bestScore = score;
            pick = static_cast<long>(i);
          }
        }
        if (pick < 0) break;
        edgeUsed[pick] = 1;
        frameDir.push_back(edgeDir[pick]);
        frameLen.push_back(edgeLen[pick]);
      }
      /*--- Without a full frame the offset cannot be resolved, fall back to one isotropic scale. ---*/
      const bool haveFrame = (frameDir.size() == nDim);

      while (nChildren < maxAgglomSize) {
        /*--- Centroid of what the CV holds so far, used only to break ties. ---*/
        su2double centroid[MAXNDIM] = {0.0};
        for (auto jPoint : members) {
          const auto* coord = fineGrid->nodes->GetCoord(jPoint);
          for (auto iDim = 0u; iDim < nDim; iDim++) centroid[iDim] += coord[iDim] / su2double(members.size());
        }

        unsigned long best = noCv;
        unsigned short bestShared = 0;
        su2double bestDist = std::numeric_limits<su2double>::max();

        for (auto cvPoint : candidates) {
          if (inCV[cvPoint]) continue;

          unsigned short shared = 0;
          for (auto jPoint : fineGrid->nodes->GetPoints(cvPoint)) shared += inCV[jPoint];

          /*--- Distance to the centroid in cells: the offset is scaled by the seed edge pointing
           *    most nearly along it. ---*/
          su2double off[MAXNDIM] = {0.0};
          for (unsigned short d = 0; d < nDim; ++d) off[d] = fineGrid->nodes->GetCoord(cvPoint)[d] - centroid[d];
          const su2double offLen = GeometryToolbox::Norm(nDim, off);

          su2double dist = 0.0;
          if (haveFrame) {
            for (size_t k = 0; k < frameDir.size(); ++k) {
              su2double p = 0.0;
              for (unsigned short d = 0; d < nDim; ++d) p += off[d] * frameDir[k][d];
              const su2double q = p / frameLen[k];
              dist += q * q;
            }
          } else {
            const su2double r = offLen / seedShortest;
            dist = r * r;
          }

          if ((shared > bestShared) || ((shared == bestShared) && (dist < bestDist))) {
            best = cvPoint;
            bestShared = shared;
            bestDist = dist;
          }
        }

        if (best == noCv) break;
        addMember(best);
      }

      for (auto jPoint : members) inCV[jPoint] = 0;
      for (auto jPoint : candidates) isCandidate[jPoint] = 0;

      /*--- Update the number of control of childrens ---*/

      nodes->SetnChildrenCV(Index_CoarseCV, nChildren);
      Index_CoarseCV++;
    } else {
      /*--- The seed point can not be agglomerated because of size, domain, streching, etc.
       move the point to the lowest priority ---*/

      MGQueue_InnerCV.MoveCV(iPoint, -1);
    }
  }

  /*--- Convert any point that was not agglomerated into a coarse point. ---*/

  for (auto iPoint = 0ul; iPoint < fineGrid->GetnPoint(); iPoint++) {
    if ((!fineGrid->nodes->GetAgglomerate(iPoint)) && (fineGrid->nodes->GetDomain(iPoint))) {
      fineGrid->nodes->SetParentCV(iPoint, Index_CoarseCV);
      if (fineGrid->nodes->GetAgglomerateIndirect(iPoint)) nodes->SetAgglomerateIndirect(Index_CoarseCV, true);
      nodes->SetChildrenCV(Index_CoarseCV, 0, iPoint);
      nodes->SetnChildrenCV(Index_CoarseCV, 1);
      Index_CoarseCV++;
    }
  }

  nPointDomain = Index_CoarseCV;
  nPoint = nPointDomain;

  /*--- Coarse neighbours, so the repair passes below can find a CV a merge can go to. ---*/

  SetPointConnectivity(fineGrid);

  /*--- Coarse CVs the repair passes must leave exactly as the agglomeration made them, and those
   *    holding a boundary node at all. ---*/
  vector<bool> mustStayAlone(nPointDomain, false);
  vector<bool> cvOnBoundary(nPointDomain, false);
  for (auto iCoarsePoint = 0ul; iCoarsePoint < nPointDomain; iCoarsePoint++)
    for (auto iChildren = 0u; iChildren < nodes->GetnChildrenCV(iCoarsePoint); iChildren++) {
      const auto iFinePoint = nodes->GetChildrenCV(iCoarsePoint, iChildren);
      if (mixedBC[iFinePoint] || onPeriodic[iFinePoint]) mustStayAlone[iCoarsePoint] = true;
      if (onPhysBoundary[iFinePoint]) cvOnBoundary[iCoarsePoint] = true;
    }

  /*--- Which physical boundaries each coarse CV sits on, as a marker-set class. Comparing classes
   *    keeps a merge inside one boundary. Halo points hold the parent sentinel and drop out. ---*/
  vector<std::pair<unsigned long, unsigned short>> cvMarker;
  for (auto iMarker = 0u; iMarker < fineGrid->GetnMarker(); iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) == SEND_RECEIVE) continue;
    for (auto iVertex = 0ul; iVertex < fineGrid->nVertex[iMarker]; iVertex++) {
      const auto iParent = fineGrid->nodes->GetParentCV(fineGrid->vertex[iMarker][iVertex]->GetNode());
      if (iParent < nPointDomain) cvMarker.push_back({iParent, static_cast<unsigned short>(iMarker)});
    }
  }
  const auto cvMarkerClass = MarkerSetClasses(nPointDomain, cvMarker);

  /*--- Columns that never advanced past their seed layer, which are not stacks. ---*/
  vector<bool> neverGrew(nPointDomain, false);
  for (auto iCV : neverGrewCV)
    if (iCV < nPointDomain) neverGrew[iCV] = true;

  /*--- A boundary CV the paving built is the base of a stack and keeps its footprint. ---*/
  auto isStackBase = [&](unsigned long iCoarsePoint) {
    return cvOnBoundary[iCoarsePoint] && (iCoarsePoint >= firstLineCV) && (iCoarsePoint < endLineCV) &&
           !neverGrew[iCoarsePoint];
  };

  /*--- The coarse connectivity only knows about CVs of this rank, so a CV reaching over a partition
   *    boundary can look isolated. ---*/
  vector<bool> touchesPartition(nPointDomain, false);
  for (auto iCoarsePoint = 0ul; iCoarsePoint < nPointDomain; iCoarsePoint++) {
    for (auto iChildren = 0u; iChildren < nodes->GetnChildrenCV(iCoarsePoint); iChildren++) {
      const auto iFinePoint = nodes->GetChildrenCV(iCoarsePoint, iChildren);
      for (auto iFinePointNeighbor : fineGrid->nodes->GetPoints(iFinePoint)) {
        if (fineGrid->nodes->GetParentCV(iFinePointNeighbor) == noCv) {
          touchesPartition[iCoarsePoint] = true;
          break;
        }
      }
      if (touchesPartition[iCoarsePoint]) break;
    }
  }

  /*--- Whether jCV may take children from iCV: the agglomeration has not pinned it, and it sits on
   *    the same boundaries. ---*/
  auto mayMerge = [&](unsigned long iCV, unsigned long jCV) {
    return !mustStayAlone[jCV] && !isStackBase(jCV) && (cvMarkerClass[jCV] == cvMarkerClass[iCV]);
  };

  /*--- Append one fine point to a coarse CV. ---*/
  auto giveChild = [&](unsigned long iFinePoint, unsigned long toCV) {
    const auto nChildren = nodes->GetnChildrenCV(toCV);
    nodes->SetChildrenCV(toCV, nChildren, iFinePoint);
    nodes->SetnChildrenCV(toCV, nChildren + 1);
    fineGrid->nodes->SetParentCV(iFinePoint, toCV);
  };

  /*--- Empty one coarse CV into another. ---*/
  auto mergeInto = [&](unsigned long fromCV, unsigned long toCV) {
    for (auto iChildren = 0u; iChildren < nodes->GetnChildrenCV(fromCV); iChildren++)
      giveChild(nodes->GetChildrenCV(fromCV, iChildren), toCV);
    nodes->SetnChildrenCV(fromCV, 0);
  };

  /*--- Neighbour with the fewest children that may take this CV, noCv if there is none. Neighbours
   *    an earlier merge in the same pass emptied are not revived. ---*/
  auto smallestPartner = [&](unsigned long iCV, unsigned short maxPartnerSize, bool keepOffPartition) {
    auto best = noCv;
    auto bestNChildren = std::numeric_limits<unsigned short>::max();
    for (auto jCV : nodes->GetPoints(iCV)) {
      const auto nChildren = nodes->GetnChildrenCV(jCV);
      if ((nChildren == 0) || (nChildren > maxPartnerSize) || (nChildren >= bestNChildren)) continue;
      if (keepOffPartition && touchesPartition[jCV]) continue;
      if (!mayMerge(iCV, jCV)) continue;
      bestNChildren = nChildren;
      best = jCV;
    }
    return best;
  };

  /*--- A CV with a single coarse neighbour is merged into it. ---*/

  for (auto iCoarsePoint = 0ul; iCoarsePoint < nPointDomain; iCoarsePoint++) {
    if (mustStayAlone[iCoarsePoint] || touchesPartition[iCoarsePoint]) continue;
    if (nodes->GetnPoint(iCoarsePoint) != 1) continue;

    const auto iTarget = nodes->GetPoint(iCoarsePoint, 0);
    if (isStackBase(iCoarsePoint) || !mayMerge(iCoarsePoint, iTarget)) continue;
    /*--- Two boundary rows that already hold more than one node each must never fuse into one
     *    oversized CV. A genuine singleton leftover may still be absorbed. ---*/
    if (cvOnBoundary[iCoarsePoint] && cvOnBoundary[iTarget] && (nodes->GetnChildrenCV(iCoarsePoint) > 1)) continue;

    /*--- Make room in the target by handing its last children to its other neighbours. The merge
     *    runs whether or not that succeeds, so the size limit can still be exceeded. ---*/
    int nAfterMerge = nodes->GetnChildrenCV(iTarget) + nodes->GetnChildrenCV(iCoarsePoint);
    for (auto jCoarsePoint : nodes->GetPoints(iTarget)) {
      if (nAfterMerge <= maxAgglomSize) break;
      /*--- The isolated CV hands anything it takes straight back below. ---*/
      if ((jCoarsePoint == iCoarsePoint) || !mayMerge(iTarget, jCoarsePoint)) continue;

      while ((nAfterMerge > maxAgglomSize) && (nodes->GetnChildrenCV(jCoarsePoint) < maxAgglomSize)) {
        const auto nChildren = nodes->GetnChildrenCV(iTarget);
        if (nChildren == 0) break;
        giveChild(nodes->GetChildrenCV(iTarget, nChildren - 1), jCoarsePoint);
        nodes->SetnChildrenCV(iTarget, nChildren - 1);
        nAfterMerge--;
      }
    }

    mergeInto(iCoarsePoint, iTarget);
  }

  /*--- A CV left holding a single child joins the neighbour with the fewest, even where that takes
   the neighbour one past maxAgglomSize. ---*/

  for (auto iCoarsePoint = 0ul; iCoarsePoint < nPointDomain; iCoarsePoint++) {
    if (nodes->GetnChildrenCV(iCoarsePoint) != 1) continue;
    if (mustStayAlone[iCoarsePoint] || isStackBase(iCoarsePoint)) continue;
    /*--- Already handled above, or truly islanded. ---*/
    if (nodes->GetnPoint(iCoarsePoint) <= 1) continue;

    const auto iTarget = smallestPartner(iCoarsePoint, std::numeric_limits<unsigned short>::max(), false);
    if (iTarget != noCv) mergeInto(iCoarsePoint, iTarget);
  }

  /*--- Merge a paved CV of at most smallStackCv children into an equally small neighbour, which
   the two passes above do not reach. Two of them can never exceed maxAgglomSize together. ---*/

  constexpr unsigned short smallStackCv = 2; /*!< \brief The block size a narrow stack emits
                                                     between flushes; see BlockFor. */

  for (auto iCoarsePoint = 0ul; iCoarsePoint < nPointDomain; iCoarsePoint++) {
    const auto nChildren = nodes->GetnChildrenCV(iCoarsePoint);
    if ((nChildren == 0) || (nChildren > smallStackCv)) continue;
    if (mustStayAlone[iCoarsePoint] || isStackBase(iCoarsePoint) || touchesPartition[iCoarsePoint]) continue;
    /*--- Interior stack fragments only, a boundary row keeps its footprint. ---*/
    if (cvOnBoundary[iCoarsePoint]) continue;

    const auto iTarget = smallestPartner(iCoarsePoint, smallStackCv, true);
    if (iTarget != noCv) mergeInto(iCoarsePoint, iTarget);
  }

  /*--- Compact the coarse numbering, squeezing out the indices the repair passes emptied. The
   children lists, indirect-agglomeration flags and owned parent indices are remapped. ---*/

  {
    vector<unsigned long> newIndex(nPointDomain, noCv);
    unsigned long nKept = 0;
    for (auto iCoarsePoint = 0ul; iCoarsePoint < nPointDomain; iCoarsePoint++)
      if (nodes->GetnChildrenCV(iCoarsePoint) > 0) newIndex[iCoarsePoint] = nKept++;

    if (nKept < nPointDomain) {
      /*--- Move the survivors down. newIndex[i] <= i, so a forward sweep never lands on a CV that has
       not been moved yet. ---*/
      for (auto iCoarsePoint = 0ul; iCoarsePoint < nPointDomain; iCoarsePoint++) {
        const auto iNew = newIndex[iCoarsePoint];
        if ((iNew == noCv) || (iNew == iCoarsePoint)) continue;
        nodes->SetChildrenCV(iNew, nodes->GetChildrenCV(iCoarsePoint));
        nodes->SetnChildrenCV(iNew, nodes->GetnChildrenCV(iCoarsePoint));
        nodes->SetAgglomerateIndirect(iNew, nodes->GetAgglomerateIndirect(iCoarsePoint));
      }
      for (auto iCoarsePoint = nKept; iCoarsePoint < nPointDomain; iCoarsePoint++)
        nodes->SetnChildrenCV(iCoarsePoint, 0);

      for (auto iFinePoint = 0ul; iFinePoint < fineGrid->GetnPointDomain(); iFinePoint++) {
        const auto iParent = fineGrid->nodes->GetParentCV(iFinePoint);
        if (iParent == noCv) continue;
        /*--- A fine point may only reference a CV the compaction kept. ---*/
        if ((iParent >= nPointDomain) || (newIndex[iParent] == noCv))
          SU2_MPI::Error("Multigrid compaction: a fine point still references an emptied coarse CV.", CURRENT_FUNCTION);
        fineGrid->nodes->SetParentCV(iFinePoint, newIndex[iParent]);
      }

      nPointDomain = nKept;
      nPoint = nKept;
      Index_CoarseCV = nKept;
    }
  }

  /*--- Reset the neighbor information. ---*/

  nodes->ResetPoints();

#ifdef HAVE_MPI
  /*--- Dealing with MPI parallelization, the objective is that the received nodes must be agglomerated
   in the same way as the donor (send) nodes. Send the node agglomeration information of the donor
   (parent and children). The agglomerated halos of this rank are set according to the rank where
   they are domain points. ---*/

  for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
    if ((config->GetMarkerAllKindBC(iMarker) == SEND_RECEIVE) && (config->GetMarkerAllSendRecv(iMarker) > 0)) {
      const auto markerS = iMarker;      // sending marker
      const auto markerR = iMarker + 1;  // receiving marker

      const auto sendTo = config->GetMarkerAllSendRecv(markerS) - 1;
      const auto receiveFrom = abs(config->GetMarkerAllSendRecv(markerR)) - 1;

      const auto nVertexS = fineGrid->nVertex[markerS];
      const auto nVertexR = fineGrid->nVertex[markerR];

      /*--- Allocate Receive and Send buffers  ---*/

      vector<unsigned long> bufferReceiveChildren(nVertexR);
      vector<unsigned long> bufferSendChildren(nVertexS);

      vector<unsigned long> bufferReceiveParent(nVertexR);
      vector<unsigned long> bufferSendParent(nVertexS);

      /*--- Copy the information that should be sent, child and parent indices. ---*/

      for (auto iVertex = 0ul; iVertex < nVertexS; iVertex++) {
        const auto iPoint = fineGrid->vertex[markerS][iVertex]->GetNode();
        bufferSendChildren[iVertex] = iPoint;
        bufferSendParent[iVertex] = fineGrid->nodes->GetParentCV(iPoint);
      }

      /*--- Send/Receive information. ---*/

      SU2_MPI::Sendrecv(bufferSendChildren.data(), nVertexS, MPI_UNSIGNED_LONG, sendTo, 0, bufferReceiveChildren.data(),
                        nVertexR, MPI_UNSIGNED_LONG, receiveFrom, 0, SU2_MPI::GetComm(), MPI_STATUS_IGNORE);
      SU2_MPI::Sendrecv(bufferSendParent.data(), nVertexS, MPI_UNSIGNED_LONG, sendTo, 1, bufferReceiveParent.data(),
                        nVertexR, MPI_UNSIGNED_LONG, receiveFrom, 1, SU2_MPI::GetComm(), MPI_STATUS_IGNORE);

      /*--- Create a list of the parent nodes without duplicates. ---*/

      auto auxParent = bufferReceiveParent;

      sort(auxParent.begin(), auxParent.end());
      auto it1 = unique(auxParent.begin(), auxParent.end());
      auxParent.resize(it1 - auxParent.begin());

      /*--- Create the local and remote vector for the parents and children CVs. ---*/

      const auto& parentRemote = bufferReceiveParent;
      vector<unsigned long> parentLocal(nVertexR);
      vector<unsigned long> childrenLocal(nVertexR);

      /*--- First pass: determine which parents will actually be used, i.e. have non-skipped
       children. ---*/
      vector<bool> parentUsed(auxParent.size(), false);
      vector<unsigned long> parentLocalIndex(auxParent.size(), noCv);

      for (auto iVertex = 0ul; iVertex < nVertexR; iVertex++) {
        const auto iPointFine = fineGrid->vertex[markerR][iVertex]->GetNode();
        auto existingParent = fineGrid->nodes->GetParentCV(iPointFine);

        /*--- Skip if already agglomerated (first-wins policy) ---*/
        if (existingParent != noCv) continue;

        /*--- Skip if received parent is invalid (sending rank didn't agglomerate this point) ---*/
        if (parentRemote[iVertex] == noCv) continue;

        /*--- Find which parent this vertex maps to ---*/
        for (auto jVertex = 0ul; jVertex < auxParent.size(); jVertex++) {
          if (parentRemote[iVertex] == auxParent[jVertex]) {
            parentUsed[jVertex] = true;
            break;
          }
        }
      }

      /*--- Assign local indices only to used parents ---*/
      unsigned long nUsedParents = 0;
      for (auto jVertex = 0ul; jVertex < auxParent.size(); jVertex++) {
        if (parentUsed[jVertex]) {
          parentLocalIndex[jVertex] = Index_CoarseCV + nUsedParents;
          nUsedParents++;
        }
      }

      /*--- Now map each received vertex to its local parent ---*/
      for (auto iVertex = 0ul; iVertex < nVertexR; iVertex++) {
        parentLocal[iVertex] = noCv;
        for (auto jVertex = 0ul; jVertex < auxParent.size(); jVertex++) {
          if (parentRemote[iVertex] == auxParent[jVertex]) {
            parentLocal[iVertex] = parentLocalIndex[jVertex];
            break;
          }
        }

        childrenLocal[iVertex] = fineGrid->vertex[markerR][iVertex]->GetNode();
      }

      /*--- Only increment by the number of parents that will actually be used ---*/
      Index_CoarseCV += nUsedParents;

      /*--- Create the final structure ---*/
      for (auto iVertex = 0ul; iVertex < nVertexR; iVertex++) {
        const auto iPointFine = childrenLocal[iVertex];

        /*--- Skip if this halo point was already agglomerated (first-wins policy) ---*/
        auto existingParent = fineGrid->nodes->GetParentCV(iPointFine);
        if (existingParent != noCv) continue;

        /*--- Skip if parent mapping is invalid (sender didn't agglomerate) ---*/
        const auto iPointCoarse = parentLocal[iVertex];
        if (iPointCoarse == noCv) continue;

        /*--- Append to existing children, don't overwrite ---*/
        auto existingChildrenCount = nodes->GetnChildrenCV(iPointCoarse);

        fineGrid->nodes->SetParentCV(iPointFine, iPointCoarse);
        nodes->SetChildrenCV(iPointCoarse, existingChildrenCount, iPointFine);
        nodes->SetnChildrenCV(iPointCoarse, existingChildrenCount + 1);
        nodes->SetDomain(iPointCoarse, false);
      }
    }
  }

#endif  // HAVE_MPI

  /*--- Update the number of points after the MPI agglomeration ---*/

  nPoint = Index_CoarseCV;

  /*--- Name each coarse point, halos too, by the smallest global index it holds, so every level
   *    carries a name its owner and the ranks that only see it agree on. ---*/

  for (auto iCoarsePoint = 0ul; iCoarsePoint < nPoint; iCoarsePoint++) {
    auto globalIndex = noCv;
    for (auto iChildren = 0u; iChildren < nodes->GetnChildrenCV(iCoarsePoint); iChildren++)
      globalIndex =
          std::min(globalIndex, fineGrid->nodes->GetGlobalIndex(nodes->GetChildrenCV(iCoarsePoint, iChildren)));
    if (globalIndex != noCv) nodes->SetGlobalIndex(iCoarsePoint, globalIndex);
  }

  /*--- Console output with the summary of the agglomeration ---*/
  unsigned long nPointFine = fineGrid->GetnPointDomain();
  unsigned long globalNPointCoarse, globalNPointFine;

  SU2_MPI::Allreduce(&nPointDomain, &globalNPointCoarse, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&nPointFine, &globalNPointFine, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());

  SetGlobalNPointDomain(globalNPointCoarse);

  if (iMesh != MESH_0) {
    /*--- Seed the coarse-level CFL with the same per-level reduction CMultiGridIntegration
          applies after every cycle. ---*/
    const su2double scale = max(su2double(1e-6), min(su2double(1.0), config->GetMGOptions().mgCflScaling[iMesh - 1]));
    config->SetCFL(iMesh, config->GetCFL(iMesh - 1) * scale);
  }

  const su2double ratio = su2double(globalNPointFine) / su2double(globalNPointCoarse);

  /*--- Stop coarsening on the size of the whole level, so the hierarchy a case gets does not
        depend on how many ranks it happens to run on. ---*/
  if (globalNPointCoarse < config->GetMGOptions().mgMinMeshSize) {
    if (rank == MASTER_NODE)
      cout << "MG level " << iMesh << " has only " << globalNPointCoarse
           << " CVs (< MG_MIN_MESHSIZE=" << config->GetMGOptions().mgMinMeshSize << "). Reducing MG levels to "
           << iMesh - 1 << "." << endl;
    config->SetMGLevels(iMesh - 1);
  } else if (rank == MASTER_NODE) {
    PrintingToolbox::CTablePrinter mgTable(&std::cout);
    mgTable.AddColumn("MG Level", 10);
    mgTable.AddColumn("CVs", 10);
    mgTable.AddColumn("Aggl. Rate", 10);
    mgTable.AddColumn("CFL", 10);
    mgTable.SetAlign(PrintingToolbox::CTablePrinter::RIGHT);

    if (iMesh == MESH_1) {
      mgTable.PrintHeader();
      mgTable << iMesh - 1 << globalNPointFine << "1/1.00" << config->GetCFL(iMesh - 1);
    }
    stringstream ss;
    ss << "1/" << std::setprecision(3) << ratio;
    mgTable << iMesh << globalNPointCoarse << ss.str() << config->GetCFL(iMesh);
    if (iMesh == config->GetnMGLevels()) {
      mgTable.PrintFooter();
    }
  }

  /*--- Euler wall seeds this level took, one line per marker. Every rank reaches the reduction. ---*/

  vector<unsigned long> eulerTakenGlobal(eulerTaken.size()), eulerRefusedGlobal(eulerRefused.size());
  SU2_MPI::Allreduce(eulerTaken.data(), eulerTakenGlobal.data(), eulerTaken.size(), MPI_UNSIGNED_LONG, MPI_SUM,
                     SU2_MPI::GetComm());
  SU2_MPI::Allreduce(eulerRefused.data(), eulerRefusedGlobal.data(), eulerRefused.size(), MPI_UNSIGNED_LONG, MPI_SUM,
                     SU2_MPI::GetComm());

  if (rank == MASTER_NODE) {
    stringstream euler;
    euler << std::fixed << std::setprecision(1);
    for (auto iMarker = 0u; iMarker < eulerTakenGlobal.size(); iMarker++) {
      const auto total = eulerTakenGlobal[iMarker] + eulerRefusedGlobal[iMarker];
      if (total == 0) continue;
      euler << "  MG level " << iMesh << " Euler wall " << config->GetMarkerCfgFileTagBound(iMarker) << ": "
            << eulerTakenGlobal[iMarker] << " seeds agglomerated, " << eulerRefusedGlobal[iMarker] << " refused above "
            << EULER_WALL_MAX_CURVATURE << " degrees of curvature ("
            << 100.0 * passivedouble(eulerRefusedGlobal[iMarker]) / passivedouble(total) << "%)\n";
    }
    levelReport += euler.str();
  }

  edgeColorGroupSize = config->GetEdgeColoringGroupSize();
}

bool CMultiGridGeometry::GeometricalCheck(unsigned long iPoint, const CGeometry* fineGrid,
                                          const CConfig* config) const {
  /*--- A control volume whose edge exceeds maxDimension times the domain's is not agglomerated.
   *    Raising both sides to the power nDim gives the same test on volumes, without the roots. ---*/
  constexpr passivedouble maxDimension = 1.2;
  su2double scale = maxDimension * maxDimension;
  if (nDim == 3) scale *= maxDimension;

  return fineGrid->nodes->GetVolume(iPoint) * scale <= config->GetDomainVolume();
}

vector<char> CMultiGridGeometry::FindMixedBoundaryNodes(const CGeometry* fineGrid, const CConfig* config) const {
  vector<char> mixed(fineGrid->GetnPoint(), 0);

  /*--- The first physical condition seen at each node, -1 until one is. A second one of a different
   *    kind is what makes the node mixed. ---*/
  vector<short> firstBC(fineGrid->GetnPoint(), -1);

  for (auto iMarker = 0u; iMarker < fineGrid->GetnMarker(); iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) == SEND_RECEIVE) continue;
    const auto bc = static_cast<short>(config->GetMarkerAllKindBC(iMarker));
    for (auto iVertex = 0ul; iVertex < fineGrid->GetnVertex(iMarker); iVertex++) {
      const auto iPoint = fineGrid->vertex[iMarker][iVertex]->GetNode();
      if (firstBC[iPoint] < 0)
        firstBC[iPoint] = bc;
      else if (firstBC[iPoint] != bc)
        mixed[iPoint] = 1;
    }
  }
  return mixed;
}

bool CMultiGridGeometry::SetBoundAgglomeration(unsigned long cvPoint, vector<short> markerSeed,
                                               const CGeometry* fineGrid, const CConfig* config,
                                               const vector<char>& mixedBC) const {
  /*--- A node where two boundary conditions of different type meet is never merged with anything. ---*/
  if (mixedBC[cvPoint]) return false;

  bool agglomerateCV = false;

  /*--- Basic condition, the point has not been previously agglomerated, it belongs to the domain,
   and has passed some basic geometrical checks. ---*/

  if ((!fineGrid->nodes->GetAgglomerate(cvPoint)) && (fineGrid->nodes->GetDomain(cvPoint)) &&
      (GeometricalCheck(cvPoint, fineGrid, config))) {
    /*--- If the point belongs to a boundary, its type must be compatible with the seed marker. ---*/

    int counter = 0;
    unsigned short copyMarker[2] = {};

    if (fineGrid->nodes->GetBoundary(cvPoint)) {
      /*--- Identify the physical markers of the vertex that we want to agglomerate. A candidate whose
       markers are all SEND_RECEIVE ends up with counter == 0 and is rejected below. ---*/

      for (auto jMarker = 0u; jMarker < fineGrid->GetnMarker(); jMarker++) {
        if (config->GetMarkerAllKindBC(jMarker) == SEND_RECEIVE) continue;
        if (fineGrid->nodes->GetVertex(cvPoint, jMarker) != -1) {
          if (counter < 2) copyMarker[counter] = jMarker;
          counter++;
        }
      }

      /*--- The basic condition is that the agglomerated vertex must have the same physical marker
       as the seed. ---*/

      /*--- Only one marker in the vertex that is going to be agglomerated ---*/

      /*--- Valley -> Valley: only if of the same type---*/
      if (counter == 1) {
        /*--- We agglomerate if there is only one marker and it is the same marker as the seed marker ---*/
        // So this is the case when in 2D we are on an edge, and in 3D we are in the interior of a surface.
        // note that this should be the same marker id, not just the same marker type.
        if ((markerSeed.size() == 1) && (copyMarker[0] == markerSeed[0])) agglomerateCV = true;
      }

      /*--- If there are two markers in the vertex that is going to be aglomerated ---*/
      if (counter == 2) {
        /*--- In 2D this is a corner and we do not agglomerate ---*/
        if (nDim == 2) {
          agglomerateCV = false;
        }
        /*--- Both markers have to be the same. ---*/
        else if (markerSeed.size() == 2) {
          if (((copyMarker[0] == markerSeed[0]) && (copyMarker[1] == markerSeed[1])) ||
              ((copyMarker[0] == markerSeed[1]) && (copyMarker[1] == markerSeed[0]))) {
            agglomerateCV = true;
          }
        }
      }
    }
    /*--- If the element belongs to the domain, it is never agglomerated with a boundary node. ---*/
    else {
      agglomerateCV = false;
    }
  }

  return agglomerateCV;
}

void CMultiGridGeometry::SetSuitableNeighbors(vector<unsigned long>& suitableIndirectNeighbors, unsigned long iPoint,
                                              const CGeometry* fineGrid) const {
  /*--- Create a list with the first neighbors, including the seed. ---*/

  vector<unsigned long> firstNeighborPoints;
  firstNeighborPoints.push_back(iPoint);
  for (auto jPoint : fineGrid->nodes->GetPoints(iPoint)) firstNeighborPoints.push_back(jPoint);

  /*--- Create a list with the second neighbors, without first, and seed neighbors. ---*/

  vector<unsigned long> secondNeighborPoints, secondOriginPoints;

  for (auto jPoint : fineGrid->nodes->GetPoints(iPoint)) {
    for (auto kPoint : fineGrid->nodes->GetPoints(jPoint)) {
      /*--- Check that the second neighbor does not belong to the first neighbors or the seed. ---*/

      auto end = firstNeighborPoints.end();
      if (find(firstNeighborPoints.begin(), end, kPoint) == end) {
        secondNeighborPoints.push_back(kPoint);  // neighbor of a neighbor, not connected to original ipoint
        secondOriginPoints.push_back(jPoint);    // the neighbor that is connected to ipoint
      }
    }
  }

  /*--- Identify those second neighbors that are repeated (candidates to be added).
   For a mesh of quads this produces a 9-point stencil from the 5-point of direct
   neighbors, and for hexs it produces a 27-point stencil. ---*/

  for (auto iNeighbor = 0ul; iNeighbor < secondNeighborPoints.size(); iNeighbor++) {
    for (auto jNeighbor = iNeighbor + 1; jNeighbor < secondNeighborPoints.size(); jNeighbor++) {
      /*--- Repeated second neighbor with different origin ---*/

      if ((secondNeighborPoints[iNeighbor] == secondNeighborPoints[jNeighbor]) &&
          (secondOriginPoints[iNeighbor] != secondOriginPoints[jNeighbor])) {
        suitableIndirectNeighbors.push_back(secondNeighborPoints[iNeighbor]);
      }
    }
  }
}

void CMultiGridGeometry::SetPointConnectivity(const CGeometry* fineGrid) {
  /*--- Temporary, CPoint (nodes) then compresses this structure. ---*/
  vector<vector<unsigned long>> points(nPoint);

  for (auto iCoarsePoint = 0ul; iCoarsePoint < nPoint; iCoarsePoint++) {
    /*--- For each child CV (of the fine grid), ---*/
    for (auto iChildren = 0u; iChildren < nodes->GetnChildrenCV(iCoarsePoint); iChildren++) {
      const auto iFinePoint = nodes->GetChildrenCV(iCoarsePoint, iChildren);
      /*--- loop over the parent CVs (coarse grid) of its (fine) neighbors. ---*/
      for (auto iFinePointNeighbor : fineGrid->nodes->GetPoints(iFinePoint)) {
        const auto iParent = fineGrid->nodes->GetParentCV(iFinePointNeighbor);
        /*--- Skip neighbors whose parent is not known yet, halo points still hold the sentinel until
         the MPI relay has run. ---*/
        if (iParent == std::numeric_limits<unsigned long>::max()) continue;
        /*--- If it is not the target coarse point, it is a coarse neighbor. ---*/
        if (iParent != iCoarsePoint) {
          /*--- Avoid duplicates. ---*/
          auto end = points[iCoarsePoint].end();
          if (find(points[iCoarsePoint].begin(), end, iParent) == end) points[iCoarsePoint].push_back(iParent);
        }
      }
    }

    /*--- See CPhysicalGeometry::SetPoint_Connectivity for why we sort. ---*/
    sort(points[iCoarsePoint].begin(), points[iCoarsePoint].end());

    /*--- Set the number of neighbors variable, this is
     important for JST and multigrid in parallel ---*/
    nodes->SetnNeighbor(iCoarsePoint, points[iCoarsePoint].size());
  }

  nodes->SetPoints(points);
}

void CMultiGridGeometry::SetVertex(const CGeometry* fineGrid, const CConfig* config) {
  nMarker = fineGrid->GetnMarker();
  unsigned short nMarkerMax = config->GetnMarkerMax();

  /*--- If any children node belong to the boundary then the entire control
   volume will belong to the boundary ---*/
  for (auto iCoarsePoint = 0ul; iCoarsePoint < nPoint; iCoarsePoint++)
    for (auto iChildren = 0u; iChildren < nodes->GetnChildrenCV(iCoarsePoint); iChildren++) {
      auto iFinePoint = nodes->GetChildrenCV(iCoarsePoint, iChildren);
      if (fineGrid->nodes->GetBoundary(iFinePoint)) {
        nodes->SetBoundary(iCoarsePoint, nMarker);
        break;
      }
    }

  vertex = new CVertex**[nMarker];
  nVertex = new unsigned long[nMarker];

  tagToMarker = new string[nMarkerMax];
  for (auto iMarkerTag = 0u; iMarkerTag < nMarkerMax; iMarkerTag++)
    tagToMarker[iMarkerTag] = fineGrid->GetMarkerTag(iMarkerTag);

  /*--- Compute the number of vertices to do the dimensionalization ---*/
  for (auto iMarker = 0u; iMarker < nMarker; iMarker++) nVertex[iMarker] = 0;

  for (auto iCoarsePoint = 0ul; iCoarsePoint < nPoint; iCoarsePoint++) {
    if (nodes->GetBoundary(iCoarsePoint)) {
      for (auto iChildren = 0u; iChildren < nodes->GetnChildrenCV(iCoarsePoint); iChildren++) {
        auto iFinePoint = nodes->GetChildrenCV(iCoarsePoint, iChildren);
        for (auto iMarker = 0u; iMarker < nMarker; iMarker++) {
          if ((fineGrid->nodes->GetVertex(iFinePoint, iMarker) != -1) &&
              (nodes->GetVertex(iCoarsePoint, iMarker) == -1)) {
            auto iVertex = nVertex[iMarker];
            nodes->SetVertex(iCoarsePoint, iVertex, iMarker);
            nVertex[iMarker]++;
          }
        }
      }
    }
  }

  for (auto iMarker = 0u; iMarker < nMarker; iMarker++) {
    vertex[iMarker] = new CVertex*[fineGrid->GetnVertex(iMarker) + 1];
    nVertex[iMarker] = 0;
  }

  for (auto iCoarsePoint = 0ul; iCoarsePoint < nPoint; iCoarsePoint++)
    if (nodes->GetBoundary(iCoarsePoint))
      for (auto iMarker = 0u; iMarker < nMarker; iMarker++) nodes->SetVertex(iCoarsePoint, -1, iMarker);

  for (auto iMarker = 0u; iMarker < nMarker; iMarker++) nVertex[iMarker] = 0;

  for (auto iCoarsePoint = 0ul; iCoarsePoint < nPoint; iCoarsePoint++) {
    if (nodes->GetBoundary(iCoarsePoint)) {
      for (auto iChildren = 0u; iChildren < nodes->GetnChildrenCV(iCoarsePoint); iChildren++) {
        auto iFinePoint = nodes->GetChildrenCV(iCoarsePoint, iChildren);
        for (auto iMarker = 0u; iMarker < fineGrid->GetnMarker(); iMarker++) {
          if ((fineGrid->nodes->GetVertex(iFinePoint, iMarker) != -1) &&
              (nodes->GetVertex(iCoarsePoint, iMarker) == -1)) {
            auto iVertex = nVertex[iMarker];
            vertex[iMarker][iVertex] = new CVertex(iCoarsePoint, nDim);
            nodes->SetVertex(iCoarsePoint, iVertex, iMarker);

            /*--- Set the transformation to apply ---*/
            unsigned long childVertex = fineGrid->nodes->GetVertex(iFinePoint, iMarker);
            unsigned short rotationKind = fineGrid->vertex[iMarker][childVertex]->GetRotationType();
            vertex[iMarker][iVertex]->SetRotationType(rotationKind);
            nVertex[iMarker]++;
          }
        }
      }
    }
  }
}

void CMultiGridGeometry::MatchActuatorDisk(const CConfig* config) {
  int iProcessor = size;

  for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
    if ((config->GetMarkerAllKindBC(iMarker) == ACTDISK_INLET) ||
        (config->GetMarkerAllKindBC(iMarker) == ACTDISK_OUTLET)) {
      for (auto iVertex = 0u; iVertex < nVertex[iMarker]; iVertex++) {
        auto iPoint = vertex[iMarker][iVertex]->GetNode();
        if (nodes->GetDomain(iPoint)) {
          vertex[iMarker][iVertex]->SetDonorPoint(iPoint, nodes->GetGlobalIndex(iPoint), iVertex, iMarker, iProcessor);
        }
      }
    }
  }
}

void CMultiGridGeometry::SetControlVolume(const CGeometry* fineGrid, unsigned short action) {
  BEGIN_SU2_OMP_SAFE_GLOBAL_ACCESS {
    /*--- Compute the area of the coarse volume ---*/
    for (auto iCoarsePoint = 0u; iCoarsePoint < nPoint; iCoarsePoint++) {
      nodes->SetVolume(iCoarsePoint, 0.0);
      su2double coarseVolume = 0.0;
      for (auto iChildren = 0u; iChildren < nodes->GetnChildrenCV(iCoarsePoint); iChildren++) {
        auto iFinePoint = nodes->GetChildrenCV(iCoarsePoint, iChildren);
        coarseVolume += fineGrid->nodes->GetVolume(iFinePoint);
      }
      nodes->SetVolume(iCoarsePoint, max(coarseVolume, EPS));
    }

    /*--- Update or not the values of faces at the edge ---*/
    if (action != ALLOCATE) {
      edges->SetZeroValues();
    }

    for (auto iCoarsePoint = 0u; iCoarsePoint < nPoint; iCoarsePoint++)
      for (auto iChildren = 0u; iChildren < nodes->GetnChildrenCV(iCoarsePoint); iChildren++) {
        auto iFinePoint = nodes->GetChildrenCV(iCoarsePoint, iChildren);

        for (auto iFinePointNeighbor : fineGrid->nodes->GetPoints(iFinePoint)) {
          auto iParent = fineGrid->nodes->GetParentCV(iFinePointNeighbor);
          if ((iParent != iCoarsePoint) && (iParent < iCoarsePoint)) {
            auto fineEdge = fineGrid->FindEdge(iFinePoint, iFinePointNeighbor);

            bool changeFaceOrientation = false;
            if (iFinePoint < iFinePointNeighbor) changeFaceOrientation = true;

            auto coarseEdge = FindEdge(iParent, iCoarsePoint);

            const auto normal = fineGrid->edges->GetNormal(fineEdge);

            if (changeFaceOrientation) {
              edges->SubNormal(coarseEdge, normal);
            } else {
              edges->AddNormal(coarseEdge, normal);
            }
          }
        }
      }

    /*--- Check if there is a normal with null area ---*/

    for (auto iEdge = 0u; iEdge < nEdge; iEdge++) {
      const auto normalFace = edges->GetNormal(iEdge);
      su2double area = GeometryToolbox::Norm(nDim, normalFace);
      if (area == 0.0) {
        su2double defaultNormal[3] = {EPS * EPS};
        edges->SetNormal(iEdge, defaultNormal);
      }
    }
  }
  END_SU2_OMP_SAFE_GLOBAL_ACCESS
}

void CMultiGridGeometry::SetBoundControlVolume(const CGeometry* fineGrid, const CConfig* config,
                                               unsigned short action) {
  su2double normal[MAXNDIM] = {0.0}, *normalFace = nullptr;

  if (action != ALLOCATE) {
    SU2_OMP_FOR_DYN(1)
    for (auto iMarker = 0u; iMarker < nMarker; iMarker++)
      for (auto iVertex = 0ul; iVertex < nVertex[iMarker]; iVertex++) vertex[iMarker][iVertex]->SetZeroValues();
    END_SU2_OMP_FOR
  }

  SU2_OMP_FOR_DYN(1)
  for (auto iMarker = 0u; iMarker < nMarker; iMarker++) {
    for (auto iVertex = 0ul; iVertex < nVertex[iMarker]; iVertex++) {
      auto iCoarsePoint = vertex[iMarker][iVertex]->GetNode();
      for (auto iChildren = 0; iChildren < nodes->GetnChildrenCV(iCoarsePoint); iChildren++) {
        auto iFinePoint = nodes->GetChildrenCV(iCoarsePoint, iChildren);
        if (fineGrid->nodes->GetVertex(iFinePoint, iMarker) != -1) {
          auto fineVertex = fineGrid->nodes->GetVertex(iFinePoint, iMarker);
          fineGrid->vertex[iMarker][fineVertex]->GetNormal(normal);
          vertex[iMarker][iVertex]->AddNormal(normal);
        }
      }
    }
  }
  END_SU2_OMP_FOR

  /*--- Check if there is a normal with null area ---*/
  SU2_OMP_FOR_DYN(1)
  for (auto iMarker = 0u; iMarker < nMarker; iMarker++) {
    for (auto iVertex = 0ul; iVertex < nVertex[iMarker]; iVertex++) {
      normalFace = vertex[iMarker][iVertex]->GetNormal();
      su2double area = GeometryToolbox::Norm(nDim, normalFace);
      if (area == 0.0)
        for (auto iDim = 0; iDim < nDim; iDim++) normalFace[iDim] = EPS * EPS;
    }
  }
  END_SU2_OMP_FOR

  SU2_OMP_SAFE_GLOBAL_ACCESS(ComputeModifiedSymmetryNormals(config);)
}

void CMultiGridGeometry::SetCoord(const CGeometry* fineGrid) {
  SU2_OMP_FOR_STAT(roundUpDiv(nPoint, omp_get_max_threads()))
  for (auto pointCoarse = 0ul; pointCoarse < nPoint; pointCoarse++) {
    auto areaParent = nodes->GetVolume(pointCoarse);
    su2double coordinates[3] = {0.0};
    for (auto iChildren = 0u; iChildren < nodes->GetnChildrenCV(pointCoarse); iChildren++) {
      auto pointFine = nodes->GetChildrenCV(pointCoarse, iChildren);
      auto areaChildren = fineGrid->nodes->GetVolume(pointFine);
      auto coordinatesFine = fineGrid->nodes->GetCoord(pointFine);
      for (auto iDim = 0u; iDim < nDim; iDim++) coordinates[iDim] += coordinatesFine[iDim] * areaChildren / areaParent;
    }
    nodes->SetCoord(pointCoarse, coordinates);
  }
  END_SU2_OMP_FOR
}

void CMultiGridGeometry::SetMultiGridWallHeatFlux(const CGeometry* fineGrid, unsigned short valMarker) {
  struct {
    const CGeometry* fineGrid;
    unsigned short marker;
    su2double* target;

    su2double Get(unsigned long iVertex) const { return fineGrid->GetCustomBoundaryHeatFlux(marker, iVertex); }
    void Set(unsigned long iVertex, const su2double& val) const { target[iVertex] = val; }

  } wallHeatFlux;

  wallHeatFlux.fineGrid = fineGrid;
  wallHeatFlux.marker = valMarker;
  wallHeatFlux.target = customBoundaryHeatFlux[valMarker];

  SetMultiGridMarkerQuantity(fineGrid, valMarker, wallHeatFlux);
}

void CMultiGridGeometry::SetMultiGridWallTemperature(const CGeometry* fineGrid, unsigned short valMarker) {
  struct {
    const CGeometry* fineGrid;
    unsigned short marker;
    su2double* target;

    su2double Get(unsigned long iVertex) const { return fineGrid->GetCustomBoundaryTemperature(marker, iVertex); }
    void Set(unsigned long iVertex, const su2double& val) const { target[iVertex] = val; }

  } wallTemperature;

  wallTemperature.fineGrid = fineGrid;
  wallTemperature.marker = valMarker;
  wallTemperature.target = customBoundaryTemperature[valMarker];

  SetMultiGridMarkerQuantity(fineGrid, valMarker, wallTemperature);
}

void CMultiGridGeometry::SetRestrictedGridVelocity(const CGeometry* fineGrid) {
  /*--- Loop over all coarse mesh points. ---*/
  SU2_OMP_FOR_STAT(roundUpDiv(nPoint, omp_get_max_threads()))
  for (unsigned long pointCoarse = 0; pointCoarse < nPoint; pointCoarse++) {
    su2double areaParent = nodes->GetVolume(pointCoarse);

    /*--- Initialize coarse grid velocity to zero. ---*/
    su2double gridVel[3] = {0.0, 0.0, 0.0};

    /*--- Loop over all of the children for this coarse CV and compute
     a grid velocity based on the values in the child CVs (fine mesh). ---*/
    for (unsigned short iChild = 0; iChild < nodes->GetnChildrenCV(pointCoarse); iChild++) {
      unsigned long pointFine = nodes->GetChildrenCV(pointCoarse, iChild);
      su2double areaChild = fineGrid->nodes->GetVolume(pointFine);
      const su2double* gridVelFine = fineGrid->nodes->GetGridVel(pointFine);
      for (unsigned short iDim = 0; iDim < nDim; iDim++) gridVel[iDim] += gridVelFine[iDim] * areaChild / areaParent;
    }

    /*--- Set the grid velocity for this coarse node. ---*/
    for (unsigned short iDim = 0; iDim < nDim; iDim++) nodes->SetGridVel(pointCoarse, iDim, gridVel[iDim]);
  }
  END_SU2_OMP_FOR
}

void CMultiGridGeometry::FindNormalNeighbor(const CConfig* config) {
  for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) != SEND_RECEIVE &&
        config->GetMarkerAllKindBC(iMarker) != INTERNAL_BOUNDARY &&
        config->GetMarkerAllKindBC(iMarker) != NEARFIELD_BOUNDARY) {
      for (auto iVertex = 0ul; iVertex < nVertex[iMarker]; iVertex++) {
        auto iPoint = vertex[iMarker][iVertex]->GetNode();

        /*--- Compute closest normal neighbor, also for halo points, which Friction_Forces visits. ---*/
        unsigned long pointNormal = 0;
        su2double* normal = vertex[iMarker][iVertex]->GetNormal();
        su2double cosMax = -1.0;
        for (auto jPoint : nodes->GetPoints(iPoint)) {
          su2double scalarProd = 0.0;
          su2double normVect = 0.0;
          su2double normNormal = 0.0;
          for (auto iDim = 0u; iDim < nDim; iDim++) {
            su2double diffCoord = nodes->GetCoord(jPoint, iDim) - nodes->GetCoord(iPoint, iDim);
            scalarProd += diffCoord * normal[iDim];
            normVect += diffCoord * diffCoord;
            normNormal += normal[iDim] * normal[iDim];
          }
          normVect = sqrt(normVect);
          normNormal = sqrt(normNormal);
          su2double cosAlpha = scalarProd / (normVect * normNormal);

          /*--- Get maximum cosine (not minimum because normals are oriented inwards) ---*/
          if (cosAlpha >= cosMax) {
            pointNormal = jPoint;
            cosMax = cosAlpha;
          }
        }
        vertex[iMarker][iVertex]->SetNormalNeighbor(pointNormal);
      }
    }
  }
}

su2double CMultiGridGeometry::ComputeLocalCurvature(const CGeometry* fineGrid, unsigned long iPoint,
                                                    unsigned short iMarker) const {
  /*--- Local curvature is the maximum angle between adjacent face normals at a boundary vertex. ---*/

  /*--- Get the vertex index for this point on this marker ---*/
  long iVertex = fineGrid->nodes->GetVertex(iPoint, iMarker);
  if (iVertex < 0) return 0.0;  // Point not on this marker

  /*--- Get the normal at this vertex ---*/
  su2double normalI[MAXNDIM] = {0.0};
  fineGrid->vertex[iMarker][iVertex]->GetNormal(normalI);
  su2double areaI = GeometryToolbox::Norm(int(nDim), normalI);

  if (areaI < EPS) return 0.0;  // Skip degenerate vertices

  /*--- Normalize the normal ---*/
  for (unsigned short iDim = 0; iDim < nDim; iDim++) {
    normalI[iDim] /= areaI;
  }

  /*--- Find maximum angle with neighboring vertices on the same marker ---*/
  su2double maxAngle = 0.0;

  /*--- Loop over edges connected to this point ---*/
  for (unsigned short iEdge = 0; iEdge < fineGrid->nodes->GetnPoint(iPoint); iEdge++) {
    unsigned long jPoint = fineGrid->nodes->GetPoint(iPoint, iEdge);

    /*--- Check if neighbor is also on this marker ---*/
    long jVertex = fineGrid->nodes->GetVertex(jPoint, iMarker);
    if (jVertex < 0) continue;  // Not on this marker

    /*--- Get normal at neighbor vertex ---*/
    su2double normalJ[MAXNDIM] = {0.0};
    fineGrid->vertex[iMarker][jVertex]->GetNormal(normalJ);
    su2double areaJ = GeometryToolbox::Norm(int(nDim), normalJ);

    if (areaJ < EPS) continue;  // Skip degenerate neighbor

    /*--- Normalize the neighbor normal ---*/
    for (unsigned short iDim = 0; iDim < nDim; iDim++) {
      normalJ[iDim] /= areaJ;
    }

    /*--- Compute dot product: cos(angle) = n_i · n_j ---*/
    su2double dotProduct = 0.0;
    for (unsigned short iDim = 0; iDim < nDim; iDim++) {
      dotProduct += normalI[iDim] * normalJ[iDim];
    }

    /*--- Clamp to [-1, 1] to avoid numerical issues with acos ---*/
    dotProduct = max(-1.0, min(1.0, dotProduct));

    /*--- Compute angle in degrees ---*/
    su2double angleRad = acos(dotProduct);
    su2double angleDeg = angleRad * 180.0 / PI_NUMBER;

    /*--- Track maximum angle ---*/
    maxAngle = max(maxAngle, angleDeg);
  }

  return maxAngle;
}

namespace {

/*--- Unit normal of a boundary at a vertex, false if the marker does not reach iPoint. Boundary
 *    normals point into the domain. ---*/
bool VertexUnitNormal(const CGeometry* grid, unsigned short nDim, unsigned long iPoint, unsigned short iMarker,
                      su2double* unitNormal) {
  const long iVertex = grid->nodes->GetVertex(iPoint, iMarker);
  if (iVertex == -1) return false;
  grid->vertex[iMarker][iVertex]->GetNormal(unitNormal);
  const su2double nrm = GeometryToolbox::Norm(nDim, unitNormal);
  if (nrm <= 0.0) return false;
  for (unsigned short d = 0; d < nDim; ++d) unitNormal[d] /= nrm;
  return true;
}

/*--- Fine layers the next coarse CV of a column holds: two, or one if that would exceed the
 *    agglomeration size limit. ---*/
unsigned long BlockFor(short int maxAgglomSize, size_t width) {
  return (width * 2 > static_cast<size_t>(maxAgglomSize)) ? 1 : 2;
}

constexpr unsigned short NO_FACE = std::numeric_limits<unsigned short>::max();
constexpr auto NO_ELEM = std::numeric_limits<unsigned long>::max();

/*--- Face an element is left by when it is entered through the given one. Only the extruded
 *    types have one. ---*/
unsigned short OppositeFace(unsigned short vtkType, unsigned short iFace) {
  switch (vtkType) {
    case QUADRILATERAL: {
      static const unsigned short opposite[4] = {2, 3, 0, 1};
      return opposite[iFace];
    }
    case HEXAHEDRON: {
      static const unsigned short opposite[6] = {2, 3, 0, 1, 5, 4};
      return opposite[iFace];
    }
    case PRISM: {
      /*--- Only the two triangles pair; the quadrilateral sides are not crossed. ---*/
      static const unsigned short opposite[5] = {NO_FACE, NO_FACE, NO_FACE, 4, 3};
      return opposite[iFace];
    }
    default:
      return NO_FACE;
  }
}

/*--- Sorted nodes of a face, the key that names it in either element holding it. ---*/
void FaceNodes(const CGeometry* grid, unsigned long iElem, unsigned short iFace, vector<unsigned long>& face) {
  const auto* elem = grid->elem[iElem];
  face.clear();
  for (unsigned short k = 0; k < elem->GetnNodesFace(iFace); ++k)
    face.push_back(elem->GetNode(elem->GetFaces(iFace, k)));
  std::sort(face.begin(), face.end());
}

/*--- Local index of the face with these nodes, or NO_FACE. ---*/
unsigned short LocalFace(const CGeometry* grid, unsigned long iElem, const vector<unsigned long>& face,
                         vector<unsigned long>& scratch) {
  for (unsigned short iFace = 0; iFace < grid->elem[iElem]->GetnFaces(); ++iFace) {
    FaceNodes(grid, iElem, iFace, scratch);
    if (scratch == face) return iFace;
  }
  return NO_FACE;
}

/*--- Whether the primal grid is available, which it is on the fine mesh only. ---*/
bool HasElements(const CGeometry* grid) { return (grid->elem != nullptr) && (grid->GetnElem() > 0); }

}  // namespace

CMultiGridGeometry::CFrontSeeds CMultiGridGeometry::SeedFrontNodes(const CGeometry* fineGrid,
                                                                   const CConfig* config) const {
  CFrontSeeds seeds;
  vector<char> taken(fineGrid->GetnPoint(), 0);

  /*--- Stiffness the smoother sees across an edge, from the dual face it carries. ---*/
  auto edgeWeight = [&](unsigned long iPoint, unsigned short iNeigh) {
    const auto jPoint = fineGrid->nodes->GetPoint(iPoint, iNeigh);
    const auto iEdge = fineGrid->nodes->GetEdge(iPoint, iNeigh);
    const su2double area = GeometryToolbox::Norm(nDim, fineGrid->edges->GetNormal(iEdge));
    return 0.5 * area * (1.0 / fineGrid->nodes->GetVolume(iPoint) + 1.0 / fineGrid->nodes->GetVolume(jPoint));
  };

  /*--- Local anisotropy at a node, the stiffest edge over the slackest. It orders the seeds so
   *    that the thinnest mesh is served first, and is zero where no edge is usable. ---*/
  auto layerStrength = [&](unsigned long iPoint) {
    su2double wMin = std::numeric_limits<su2double>::max(), wMax = 0.0;

    for (auto iNeigh = 0u; iNeigh < fineGrid->nodes->GetnPoint(iPoint); ++iNeigh) {
      const su2double w = edgeWeight(iPoint, iNeigh);
      wMax = std::max(wMax, w);
      wMin = std::min(wMin, w);
    }

    if (wMax <= 0.0) return su2double(0.0);
    return (wMin > 0.0) ? wMax / wMin : su2double(1.0);
  };

  /*--- Paving order: a no-slip wall first, a slip wall next, everything else last. ---*/
  auto tierOfBC = [](unsigned short bc) -> char {
    if ((bc == HEAT_FLUX) || (bc == ISOTHERMAL) || (bc == CHT_WALL_INTERFACE) || (bc == SMOLUCHOWSKI_MAXWELL)) return 0;
    return (bc == EULER_WALL) ? 1 : 2;
  };

  for (auto iMarker = 0u; iMarker < fineGrid->GetnMarker(); iMarker++) {
    const auto bc = config->GetMarkerAllKindBC(iMarker);
    /*--- Periodic boundaries have their own matching, and a halo marker is not a boundary. ---*/
    if ((bc == SEND_RECEIVE) || (bc == PERIODIC_BOUNDARY)) continue;

    for (auto iVertex = 0ul; iVertex < fineGrid->GetnVertex(iMarker); iVertex++) {
      const auto iPoint = fineGrid->vertex[iMarker][iVertex]->GetNode();
      if (!fineGrid->nodes->GetDomain(iPoint)) continue;
      if (fineGrid->nodes->GetAgglomerate(iPoint)) continue;
      if (taken[iPoint]) continue; /*--- A node on two markers seeds only one column. ---*/

      su2double normal[MAXNDIM] = {0.0};
      if (!VertexUnitNormal(fineGrid, nDim, iPoint, iMarker, normal)) continue;

      /*--- Every boundary node seeds. Seeding only part of a boundary leaves patches with no
       *    neighbour to pair with, and a patch below full width coarsens worse than no paving. ---*/
      const su2double strength = layerStrength(iPoint);
      if (strength <= 0.0) continue;

      /*--- A column claims its seed before the boundary pass runs, so the Euler wall curvature
       *    limit is applied here too, on the same terms. ---*/
      if ((bc == EULER_WALL) && !fineGrid->boundIsStraight[iMarker] &&
          (ComputeLocalCurvature(fineGrid, iPoint, iMarker) >= EULER_WALL_MAX_CURVATURE)) {
        seeds.nRefusedCurvature++;
        continue;
      }

      std::array<su2double, MAXNDIM> n0{};
      for (unsigned short d = 0; d < nDim; ++d) n0[d] = normal[d];
      seeds.node.push_back(iPoint);
      seeds.normal.push_back(n0);
      seeds.strength.push_back(strength);
      seeds.tier.push_back(tierOfBC(bc));
      taken[iPoint] = 1;
    }
  }

  /*--- Most anisotropic first, so the thinnest mesh takes contested nodes, with the global index
   *    as the tie-break. ---*/
  vector<unsigned long> order(seeds.node.size());
  for (auto i = 0ul; i < order.size(); ++i) order[i] = i;
  std::sort(order.begin(), order.end(), [&](unsigned long a, unsigned long b) {
    if (seeds.strength[a] != seeds.strength[b]) return seeds.strength[a] > seeds.strength[b];
    return fineGrid->nodes->GetGlobalIndex(seeds.node[a]) < fineGrid->nodes->GetGlobalIndex(seeds.node[b]);
  });

  CFrontSeeds sorted;
  sorted.nRefusedCurvature = seeds.nRefusedCurvature;
  sorted.node.reserve(order.size());
  sorted.normal.reserve(order.size());
  sorted.strength.reserve(order.size());
  sorted.tier.reserve(order.size());
  for (auto i : order) {
    sorted.node.push_back(seeds.node[i]);
    sorted.normal.push_back(seeds.normal[i]);
    sorted.strength.push_back(seeds.strength[i]);
    sorted.tier.push_back(seeds.tier[i]);
  }
  return sorted;
}
vector<vector<unsigned long>> CMultiGridGeometry::BuildFrontPatches(const CFrontSeeds& seeds, const CGeometry* fineGrid,
                                                                    const CConfig* config, const vector<char>& mixedBC,
                                                                    vector<CWalkState>& walk) const {
  /*--- A boundary face is already the footprint of one element strip, so it is taken as the patch.
   *    Seeds it leaves over are grouped by repeated pairwise matching. ---*/
  const auto nSeeds = seeds.node.size();
  const unsigned long maxGroup = (nDim == 2) ? 2 : 4;

  /*--- Marker-set class of each seed. Seeds may only be matched when these agree. ---*/
  const auto nMarkerFine = fineGrid->GetnMarker();
  vector<std::pair<unsigned long, unsigned short>> seedMarker;
  for (unsigned long si = 0; si < nSeeds; ++si)
    for (auto iMarker = 0u; iMarker < nMarkerFine; iMarker++)
      if ((config->GetMarkerAllKindBC(iMarker) != SEND_RECEIVE) &&
          (fineGrid->nodes->GetVertex(seeds.node[si], iMarker) != -1))
        seedMarker.push_back({si, static_cast<unsigned short>(iMarker)});
  const auto sig = MarkerSetClasses(nSeeds, seedMarker);

  /*--- Seed-to-seed adjacency, inherited from the boundary nodes' mesh connectivity. ---*/
  vector<long> seedOfNode(fineGrid->GetnPoint(), -1);
  for (unsigned long si = 0; si < nSeeds; ++si) seedOfNode[seeds.node[si]] = static_cast<long>(si);

  vector<vector<unsigned long>> adj(nSeeds);
  for (unsigned long si = 0; si < nSeeds; ++si)
    for (auto jPoint : fineGrid->nodes->GetPoints(seeds.node[si])) {
      const auto sj = seedOfNode[jPoint];
      if ((sj >= 0) && (static_cast<unsigned long>(sj) != si)) adj[si].push_back(static_cast<unsigned long>(sj));
    }

  /*--- Global point index of each seed, used below as the partitioning-independent sort key. ---*/
  vector<unsigned long> sgkey(nSeeds);
  for (unsigned long si = 0; si < nSeeds; ++si) sgkey[si] = fineGrid->nodes->GetGlobalIndex(seeds.node[si]);

  /*--- Boundary faces whose nodes are all seeds, taken in a partitioning independent order and
   *    claimed whole, so consecutive faces sharing a node cannot both become a patch. ---*/
  vector<long> faceOfSeed(nSeeds, -1);
  vector<CWalkState> faceWalk;
  if (HasElements(fineGrid)) {
    struct CFaceSeed {
      unsigned long key;        /*!< \brief Lowest global index on the face. */
      vector<unsigned long> si; /*!< \brief Its seeds. */
      CWalkState walk;          /*!< \brief Element strip it opens. */
    };
    vector<CFaceSeed> candidates;
    vector<unsigned long> face, faceScratch;

    for (auto iMarker = 0u; iMarker < fineGrid->GetnMarker(); iMarker++) {
      const auto bc = config->GetMarkerAllKindBC(iMarker);
      if ((bc == SEND_RECEIVE) || (bc == PERIODIC_BOUNDARY)) continue;

      for (auto iElem = 0ul; iElem < fineGrid->nElemBound[iMarker]; iElem++) {
        const auto* bElem = fineGrid->bound[iMarker][iElem];
        if (bElem->GetnNodes() > maxGroup) continue;

        CFaceSeed cand;
        cand.key = std::numeric_limits<unsigned long>::max();
        face.clear();
        bool ok = true;
        for (unsigned short k = 0; (k < bElem->GetnNodes()) && ok; ++k) {
          const auto iPoint = bElem->GetNode(k);
          const auto si = seedOfNode[iPoint];
          ok = (si >= 0) && !mixedBC[iPoint];
          if (!ok) break;
          face.push_back(iPoint);
          cand.si.push_back(static_cast<unsigned long>(si));
          cand.key = std::min(cand.key, sgkey[si]);
        }
        if (!ok) continue;
        for (auto si : cand.si) ok = ok && (sig[si] == sig[cand.si.front()]);
        if (!ok) continue;

        std::sort(face.begin(), face.end());
        const auto iVolume = bElem->GetDomainElement();
        const auto iFace = LocalFace(fineGrid, iVolume, face, faceScratch);
        if (iFace == NO_FACE) continue;
        if (OppositeFace(fineGrid->elem[iVolume]->GetVTKType(), iFace) == NO_FACE) continue;

        cand.walk = {iVolume, iFace};
        candidates.push_back(std::move(cand));
      }
    }

    std::sort(candidates.begin(), candidates.end(),
              [](const CFaceSeed& a, const CFaceSeed& b) { return a.key < b.key; });
    for (const auto& cand : candidates) {
      bool free = true;
      for (auto si : cand.si) free = free && (faceOfSeed[si] < 0);
      if (!free) continue;
      for (auto si : cand.si) faceOfSeed[si] = static_cast<long>(faceWalk.size());
      faceWalk.push_back(cand.walk);
    }
  }

  vector<vector<unsigned long>> groups(faceWalk.size());
  vector<unsigned long> groupOf(nSeeds);
  /*--- A patch taken from a face is final and takes no part in the matching. ---*/
  vector<char> frozen(faceWalk.size(), 1);
  groups.reserve(nSeeds + faceWalk.size());

  for (unsigned long si = 0; si < nSeeds; ++si)
    if (faceOfSeed[si] >= 0) groups[faceOfSeed[si]].push_back(si);
  for (unsigned long si = 0; si < nSeeds; ++si)
    if (faceOfSeed[si] < 0) {
      groups.push_back({si});
      frozen.push_back(0);
    }
  for (unsigned long g = 0; g < groups.size(); ++g)
    for (auto si : groups[g]) groupOf[si] = g;

  const unsigned nRounds = (maxGroup <= 2) ? 1 : 2;

  /*--- One admissible merge of two groups, weighted by how many seed-to-seed adjacencies they
   *    share: 2 for a group lying alongside, 1 for one continuing in the same direction. ---*/
  struct CMerge {
    unsigned long g, h;       /*!< \brief The two groups, g < h. */
    unsigned long weight;     /*!< \brief Shared adjacencies: 2 makes a square, 1 makes a strip. */
    unsigned long size;       /*!< \brief Seeds the merged group would hold. */
    unsigned long keyG, keyH; /*!< \brief Their global-index keys, the deterministic tie-break. */
  };

  vector<CMerge> merges;
  vector<unsigned long> touched, nShared(nSeeds, 0);
  vector<unsigned long> gkey;
  vector<char> consumed;

  for (unsigned round = 0; round < nRounds; ++round) {
    const auto nGroups = groups.size();

    /*--- Sort key of each group: the smallest global point index it holds. ---*/
    gkey.assign(nGroups, std::numeric_limits<unsigned long>::max());
    for (unsigned long g = 0; g < nGroups; ++g)
      for (auto si : groups[g]) gkey[g] = std::min(gkey[g], sgkey[si]);

    /*--- Every merge this round could make, counted once per unordered pair by taking only
     *    h > g. ---*/
    merges.clear();
    for (unsigned long g = 0; g < nGroups; ++g) {
      /*--- A node where two different boundary conditions meet stays a patch of its own, so both
       *    sides of a merge are tested for it. ---*/
      if (frozen[g] || mixedBC[seeds.node[groups[g].front()]]) continue;
      touched.clear();
      for (auto si : groups[g])
        for (auto sj : adj[si]) {
          const auto h = groupOf[sj];
          if (h <= g) continue;
          if (frozen[h] || mixedBC[seeds.node[groups[h].front()]]) continue;
          if (groups[g].size() + groups[h].size() > maxGroup) continue;
          if (sig[groups[h].front()] != sig[groups[g].front()]) continue;
          if (nShared[h]++ == 0) touched.push_back(h);
        }
      for (auto h : touched) {
        merges.push_back(
            {g, h, nShared[h], static_cast<unsigned long>(groups[g].size() + groups[h].size()), gkey[g], gkey[h]});
        nShared[h] = 0;
      }
    }

    /*--- Best merges first over all groups at once, so every square is considered before the first
     *    strip. At equal weight the bigger patch wins, to fill maxGroup before settling for less. ---*/
    std::sort(merges.begin(), merges.end(), [](const CMerge& a, const CMerge& b) {
      if (a.weight != b.weight) return a.weight > b.weight;
      if (a.size != b.size) return a.size > b.size;
      if (a.keyG != b.keyG) return a.keyG < b.keyG;
      return a.keyH < b.keyH;
    });

    consumed.assign(nGroups, 0);
    vector<vector<unsigned long>> merged;
    vector<char> mergedFrozen;
    merged.reserve(nGroups);

    for (const auto& m : merges) {
      if (consumed[m.g] || consumed[m.h]) continue;
      consumed[m.g] = consumed[m.h] = 1;
      auto group = groups[m.g];
      group.insert(group.end(), groups[m.h].begin(), groups[m.h].end());
      merged.push_back(std::move(group));
      mergedFrozen.push_back(0);
    }
    /*--- Whatever found no partner passes through unchanged. ---*/
    for (unsigned long g = 0; g < nGroups; ++g)
      if (!consumed[g]) {
        merged.push_back(std::move(groups[g]));
        mergedFrozen.push_back(frozen[g]);
      }

    groups = std::move(merged);
    frozen = std::move(mergedFrozen);
    for (unsigned long g = 0; g < groups.size(); ++g)
      for (auto si : groups[g]) groupOf[si] = g;
  }

  /*--- A patch keeps the strip it opened only while it is still exactly that face. ---*/
  walk.assign(groups.size(), {NO_ELEM, NO_FACE});
  for (unsigned long g = 0; g < groups.size(); ++g) {
    const auto id = faceOfSeed[groups[g].front()];
    if (id < 0) continue;
    bool whole = true;
    for (auto si : groups[g]) whole = whole && (faceOfSeed[si] == id);
    if (whole) walk[g] = faceWalk[id];
  }

  return groups;
}

string CMultiGridGeometry::PaveAdvancingFronts(unsigned long& Index_CoarseCV, const CGeometry* fineGrid,
                                               const CConfig* config, unsigned short iMesh, const vector<char>& mixedBC,
                                               const vector<char>& onPhysBoundary, const vector<char>& onPeriodic,
                                               vector<unsigned long>& neverGrewCV) {
  /*--- Columns rise from the boundary patches one layer per round, and one that runs into a
   *    partition interface is handed to the rank beyond it. ---*/
  const auto nPointFine = fineGrid->GetnPoint();
  constexpr auto noColumn = std::numeric_limits<unsigned long>::max();
  const short int maxAgglomSize = MaxAgglomSize(nDim);

  /*--- SeedFrontNodes returns the seeds ordered by anisotropy. ---*/
  const auto seeds = SeedFrontNodes(fineGrid, config);
  vector<CWalkState> walkOf;
  const auto patches = BuildFrontPatches(seeds, fineGrid, config, mixedBC, walkOf);

  /*--- Patches take their seeds in seed order, so the most anisotropic boundary is served first. ---*/
  vector<unsigned long> order(patches.size()), patchKey(patches.size(), noColumn);
  for (auto iPatch = 0ul; iPatch < patches.size(); ++iPatch) {
    order[iPatch] = iPatch;
    for (auto si : patches[iPatch]) patchKey[iPatch] = std::min(patchKey[iPatch], si);
  }
  std::sort(order.begin(), order.end(), [&](unsigned long a, unsigned long b) { return patchKey[a] < patchKey[b]; });

  vector<unsigned long> columnOf(nPointFine, noColumn), layerOf(nPointFine, 0);

  /*--- Per column state. Columns inherited from another rank are appended while the sweeps run. ---*/
  vector<vector<unsigned long>> layer(patches.size());
  vector<unsigned long> depthOf(patches.size(), 0);
  vector<char> alive(patches.size(), 0);
  /*--- A column that started on a boundary patch opens with a boundary row, an inherited one
   *    continues in open mesh and has no such row. ---*/
  vector<char> isSeeded(patches.size(), 1);
  /*--- A patch never straddles two markers, so its tier is that of any of its seeds. ---*/
  vector<char> tierOf(patches.size(), 0);

  /*--- Where each node of the current layer is travelling: the step it last took, or at the
   *    boundary the inward normal there. ---*/
  vector<vector<std::array<su2double, MAXNDIM>>> dirOf(patches.size());

  for (auto iPatch : order) {
    for (auto si : patches[iPatch]) {
      const auto iPoint = seeds.node[si];
      if (columnOf[iPoint] != noColumn) continue;
      if (fineGrid->nodes->GetAgglomerate(iPoint) || !fineGrid->nodes->GetDomain(iPoint)) continue;
      if (!GeometricalCheck(iPoint, fineGrid, config)) continue;
      columnOf[iPoint] = iPatch;
      layer[iPatch].push_back(iPoint);
      dirOf[iPatch].push_back(seeds.normal[si]);
    }
    tierOf[iPatch] = seeds.tier[patches[iPatch].front()];
    /*--- A strip is only followed from the whole face that opened it. ---*/
    if (layer[iPatch].size() != patches[iPatch].size()) walkOf[iPatch] = {NO_ELEM, NO_FACE};
  }

  /*--- A column may take a node only if it is free and carries no condition of its own. ---*/
  auto admissible = [&](unsigned long jPoint) {
    return (columnOf[jPoint] == noColumn) && fineGrid->nodes->GetDomain(jPoint) &&
           !fineGrid->nodes->GetAgglomerate(jPoint) && !onPhysBoundary[jPoint] && !onPeriodic[jPoint] &&
           !mixedBC[jPoint] && GeometricalCheck(jPoint, fineGrid, config);
  };

  /*--- The SEND_RECEIVE marker pairs, and where each halo node sits in the flat exchange buffer.
   *    A handover travels the opposite way to the usual exchange. ---*/
  struct CHandoverPair {
    unsigned short markerS, markerR;
    int sendTo, receiveFrom;
    unsigned long nVertexS, nVertexR, offS, offR;
  };
  vector<CHandoverPair> handPairs;
  unsigned long nSendTotal = 0, nRecvTotal = 0;
  for (auto iMarker = 0u; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (!((config->GetMarkerAllKindBC(iMarker) == SEND_RECEIVE) && (config->GetMarkerAllSendRecv(iMarker) > 0)))
      continue;
    CHandoverPair hp;
    hp.markerS = iMarker;
    hp.markerR = iMarker + 1;
    hp.sendTo = config->GetMarkerAllSendRecv(hp.markerS) - 1;
    hp.receiveFrom = abs(config->GetMarkerAllSendRecv(hp.markerR)) - 1;
    hp.nVertexS = fineGrid->nVertex[hp.markerS];
    hp.nVertexR = fineGrid->nVertex[hp.markerR];
    hp.offS = nSendTotal;
    hp.offR = nRecvTotal;
    nSendTotal += hp.nVertexS;
    nRecvTotal += hp.nVertexR;
    handPairs.push_back(hp);
  }

  /*--- Where a halo node sits in the flat receive buffer, and which pair owns each slot. The
   *    vertex within the pair is the slot less that pair's offset. ---*/
  vector<long> haloSlot(nPointFine, -1);
  vector<unsigned short> pairOfSlot(nRecvTotal, 0);
  for (auto iPair = 0ul; iPair < handPairs.size(); ++iPair) {
    const auto& hp = handPairs[iPair];
    for (auto iVertex = 0ul; iVertex < hp.nVertexR; iVertex++) {
      const auto iPoint = fineGrid->vertex[hp.markerR][iVertex]->GetNode();
      haloSlot[iPoint] = static_cast<long>(hp.offR + iVertex);
      pairOfSlot[hp.offR + iVertex] = static_cast<unsigned short>(iPair);
    }
  }

  /*--- Summed over all ranks for the report. ---*/
  enum {
    P_COLUMNS,
    P_SEEDS,
    P_CVS,
    P_COVERED,
    P_SEED_CURV,
    P_HANDED,
    P_ADOPTED,
    P_DROPPED,
    P_PATCH1,
    P_PATCH2,
    P_PATCH3,
    P_PATCH4,
    P_COUNT
  };
  unsigned long ct[P_COUNT] = {0};
  ct[P_SEEDS] = seeds.node.size();
  ct[P_SEED_CURV] = seeds.nRefusedCurvature;

  vector<unsigned long> candidates, haloWanted, distinct, faceAhead, faceScratch;
  vector<std::array<su2double, MAXNDIM>> stepDir, haloStep;
  vector<unsigned long> haloClaim(nPointFine, noColumn);
  vector<unsigned long> tagOut(nRecvTotal, 0), tagIn(nSendTotal, 0);
  /*--- The direction a handed over column travels. It only steers discrete choices and is never
   *    differentiated, so it crosses as a passive type. ---*/
  using CPassiveMPI = SelectMPIWrapper<passivedouble>::W;
  vector<passivedouble> dirOut(nRecvTotal * nDim, 0.0), dirIn(nSendTotal * nDim, 0.0);

  /*--- One tier is paved out everywhere before the next starts, so an inherited column belongs to
   *    the tier that is running. ---*/
  constexpr char nTier = 3;
  vector<unsigned long> active;
  for (char tier = 0; tier < nTier; ++tier) {
    /*--- The columns of this tier still advancing, in seed order. A column that stops drops out at
     *    the end of the round, so a deep mesh does not rescan the ones that finished early. ---*/
    active.clear();
    for (auto iColumn : order)
      if (tierOf[iColumn] == tier) {
        alive[iColumn] = !layer[iColumn].empty();
        if (alive[iColumn]) active.push_back(iColumn);
      }

    /*--- Advance every column as far as it goes here, then offer the ones an interface stopped. ---*/
    for (;;) {
      for (unsigned long iRound = 1;; ++iRound) {
        bool advanced = false;

        for (auto iColumn : active) {
          if (!alive[iColumn]) continue;
          const auto width = layer[iColumn].size();

          /*--- Successors beyond the interface are tracked apart: this rank cannot claim them,
           *    only offer the column to their owner. ---*/
          candidates.clear();
          haloWanted.clear();
          haloStep.clear();
          stepDir.clear();

          /*--- While the primal grid still carries the column, the layer ahead is the far face of
           *    the element it stands in, so the mesh names it and nothing is chosen. ---*/
          bool walked = false;
          if (walkOf[iColumn].elem != NO_ELEM) {
            const auto iElem = walkOf[iColumn].elem;
            const auto jFace = OppositeFace(fineGrid->elem[iElem]->GetVTKType(), walkOf[iColumn].face);
            if (jFace != NO_FACE) {
              FaceNodes(fineGrid, iElem, jFace, faceAhead);
              if (faceAhead.size() == width) {
                size_t nFree = 0, nHalo = 0;
                for (auto jPoint : faceAhead) {
                  if (admissible(jPoint))
                    nFree++;
                  else if (!fineGrid->nodes->GetDomain(jPoint) && (haloSlot[jPoint] >= 0) &&
                           (haloClaim[jPoint] == noColumn))
                    nHalo++;
                }

                /*--- One step for the whole layer, which steers it on if the strip runs out. ---*/
                std::array<su2double, MAXNDIM> step{};
                for (auto jPoint : faceAhead)
                  for (unsigned short d = 0; d < nDim; ++d)
                    step[d] += fineGrid->nodes->GetCoord(jPoint, d) / su2double(width);
                for (auto iPoint : layer[iColumn])
                  for (unsigned short d = 0; d < nDim; ++d)
                    step[d] -= fineGrid->nodes->GetCoord(iPoint, d) / su2double(width);
                const su2double len = GeometryToolbox::Norm(nDim, step.data());
                if (len > 0.0)
                  for (unsigned short d = 0; d < nDim; ++d) step[d] /= len;

                if (nFree == width) {
                  candidates = faceAhead;
                  stepDir.assign(width, step);
                  const auto jElem = fineGrid->elem[iElem]->GetNeighborElements(jFace);
                  walkOf[iColumn] = {NO_ELEM, NO_FACE};
                  if (jElem >= 0) {
                    const auto kFace = LocalFace(fineGrid, jElem, faceAhead, faceScratch);
                    if (kFace != NO_FACE) walkOf[iColumn] = {static_cast<unsigned long>(jElem), kFace};
                  }
                  walked = true;
                } else if (nHalo == width) {
                  haloWanted = faceAhead;
                  haloStep.assign(width, step);
                  walked = true;
                }
              }
            }
          }

          /*--- Off the strip the column carries on by the way it was going. ---*/
          if (!walked) walkOf[iColumn] = {NO_ELEM, NO_FACE};

          if (!walked)
            for (size_t k = 0; k < layer[iColumn].size(); ++k) {
              const auto iPoint = layer[iColumn][k];
              const auto& marching = dirOf[iColumn][k];

              /*--- Where this node goes is decided before whether it may: the neighbour that best
               *    carries on the way it was travelling, and only that one is then tested. ---*/
              auto best = noColumn;
              su2double bestAlign = -2.0;
              std::array<su2double, MAXNDIM> bestStep{};

              for (auto iNeigh = 0u; iNeigh < fineGrid->nodes->GetnPoint(iPoint); ++iNeigh) {
                const auto jPoint = fineGrid->nodes->GetPoint(iPoint, iNeigh);

                su2double step[MAXNDIM] = {0.0};
                GeometryToolbox::Distance(nDim, fineGrid->nodes->GetCoord(jPoint), fineGrid->nodes->GetCoord(iPoint),
                                          step);
                const su2double len = GeometryToolbox::Norm(nDim, step);
                if (len <= 0.0) continue;
                for (unsigned short d = 0; d < nDim; ++d) step[d] /= len;

                const su2double align = GeometryToolbox::DotProduct(nDim, step, marching.data());
                if (align > bestAlign) {
                  bestAlign = align;
                  best = jPoint;
                  for (unsigned short d = 0; d < nDim; ++d) bestStep[d] = step[d];
                }
              }

              if (best == noColumn) continue;

              if (admissible(best)) {
                candidates.push_back(best);
                stepDir.push_back(bestStep);
              } else if (!fineGrid->nodes->GetDomain(best) && (haloSlot[best] >= 0) && (haloClaim[best] == noColumn)) {
                haloWanted.push_back(best);
                haloStep.push_back(bestStep);
              }
            }

          /*--- A column advances only onto a whole layer of its own width, one successor per node
           *    and no two of them the same. ---*/
          auto complete = [&](vector<unsigned long>& set) {
            if (set.size() != width) return false;
            distinct = set;
            std::sort(distinct.begin(), distinct.end());
            distinct.erase(std::unique(distinct.begin(), distinct.end()), distinct.end());
            if (distinct.size() != width) return false;
            return true;
          };

          if (complete(candidates)) {
            for (auto jPoint : candidates) {
              columnOf[jPoint] = iColumn;
              layerOf[jPoint] = iRound;
            }
            depthOf[iColumn] = iRound;
            layer[iColumn] = candidates;
            dirOf[iColumn] = stepDir;
            advanced = true;
            continue;
          }

          /*--- Nothing left here. If the whole layer wants to step across an interface, offer the
           *    column to the owner of that mesh; a layer split by the interface is let go. ---*/
          alive[iColumn] = 0;
          if ((size > 1) && complete(haloWanted)) {
            /*--- An offer is named by the lowest interface position it covers, which both ranks
             *    read off the same matched vertex lists. ---*/
            for (auto jPoint : haloWanted) haloClaim[jPoint] = iColumn;
            for (auto k = 0ul; k < haloWanted.size(); ++k)
              for (unsigned short d = 0; d < nDim; ++d)
                dirOut[haloSlot[haloWanted[k]] * nDim + d] = SU2_TYPE::GetValue(haloStep[k][d]);

            for (auto iPair = 0ul; iPair < handPairs.size(); ++iPair) {
              auto tag = std::numeric_limits<unsigned long>::max();
              for (auto jPoint : haloWanted)
                if (pairOfSlot[haloSlot[jPoint]] == iPair)
                  tag = std::min(tag, static_cast<unsigned long>(haloSlot[jPoint]) - handPairs[iPair].offR);
              if (tag == std::numeric_limits<unsigned long>::max()) continue;

              tag += 1; /*--- Zero means no offer. ---*/
              for (auto jPoint : haloWanted)
                if (pairOfSlot[haloSlot[jPoint]] == iPair) tagOut[haloSlot[jPoint]] = tag;
              ct[P_HANDED]++;
            }
          }
        }

        active.erase(
            std::remove_if(active.begin(), active.end(), [&](unsigned long iColumn) { return !alive[iColumn]; }),
            active.end());
        if (!advanced) break;
      }

      if (size <= 1) break;

      /*--- Every rank reaches this exchange and the collective that follows it. ---*/
      for (const auto& hp : handPairs) {
        SU2_MPI::Sendrecv(tagOut.data() + hp.offR, hp.nVertexR, MPI_UNSIGNED_LONG, hp.receiveFrom, 0,
                          tagIn.data() + hp.offS, hp.nVertexS, MPI_UNSIGNED_LONG, hp.sendTo, 0, SU2_MPI::GetComm(),
                          MPI_STATUS_IGNORE);
        CPassiveMPI::Sendrecv(dirOut.data() + hp.offR * nDim, hp.nVertexR * nDim, MPI_DOUBLE, hp.receiveFrom, 1,
                              dirIn.data() + hp.offS * nDim, hp.nVertexS * nDim, MPI_DOUBLE, hp.sendTo, 1,
                              SU2_MPI::GetComm(), MPI_STATUS_IGNORE);
      }

      /*--- Grouping the arrivals by tag rebuilds the footprint the sender stood on. The map orders
       *    the tags, so every rank adopts in the same order. ---*/
      map<std::pair<unsigned long, unsigned long>, vector<std::pair<unsigned long, unsigned long>>> adopted;
      for (auto iPair = 0ul; iPair < handPairs.size(); ++iPair) {
        const auto& hp = handPairs[iPair];
        for (auto iVertex = 0ul; iVertex < hp.nVertexS; iVertex++) {
          const auto tag = tagIn[hp.offS + iVertex];
          if (tag != 0)
            adopted[{iPair, tag}].push_back({fineGrid->vertex[hp.markerS][iVertex]->GetNode(), hp.offS + iVertex});
        }
      }

      unsigned long nAdopted = 0;
      vector<unsigned long> group;
      vector<std::array<su2double, MAXNDIM>> inheritedDir;
      for (auto& item : adopted) {
        auto& arrivals = item.second;
        std::sort(arrivals.begin(), arrivals.end());
        arrivals.erase(std::unique(arrivals.begin(), arrivals.end(),
                                   [](const std::pair<unsigned long, unsigned long>& a,
                                      const std::pair<unsigned long, unsigned long>& b) { return a.first == b.first; }),
                       arrivals.end());

        group.clear();
        for (const auto& arrival : arrivals) group.push_back(arrival.first);

        /*--- The mesh may have been taken since the offer was made, and a footprint is adopted whole
         *    or not at all. ---*/
        bool free = !group.empty();
        for (auto iPoint : group) free = free && admissible(iPoint);
        if (!free) {
          ct[P_DROPPED]++;
          continue;
        }

        /*--- The column keeps travelling the way the rank that offered it was going. ---*/
        inheritedDir.clear();
        for (const auto& arrival : arrivals) {
          std::array<su2double, MAXNDIM> dir{};
          for (unsigned short d = 0; d < nDim; ++d) dir[d] = dirIn[arrival.second * nDim + d];
          inheritedDir.push_back(dir);
        }

        /*--- Pick the strip up again on this side: of the two elements holding the arriving face,
         *    the column enters the one ahead of it. ---*/
        CWalkState state{NO_ELEM, NO_FACE};
        if (HasElements(fineGrid)) {
          faceAhead = group;
          std::sort(faceAhead.begin(), faceAhead.end());
          su2double faceCentre[MAXNDIM] = {0.0};
          for (auto iPoint : faceAhead)
            for (unsigned short d = 0; d < nDim; ++d)
              faceCentre[d] += fineGrid->nodes->GetCoord(iPoint, d) / su2double(faceAhead.size());

          for (auto iElem = 0u; iElem < fineGrid->nodes->GetnElem(faceAhead.front()); ++iElem) {
            const auto jElem = fineGrid->nodes->GetElem(faceAhead.front(), iElem);
            const auto jFace = LocalFace(fineGrid, jElem, faceAhead, faceScratch);
            if (jFace == NO_FACE) continue;
            if (OppositeFace(fineGrid->elem[jElem]->GetVTKType(), jFace) == NO_FACE) continue;

            const auto nNode = fineGrid->elem[jElem]->GetnNodes();
            su2double ahead = 0.0;
            for (unsigned short d = 0; d < nDim; ++d) {
              su2double centre = 0.0;
              for (unsigned short k = 0; k < nNode; ++k)
                centre += fineGrid->nodes->GetCoord(fineGrid->elem[jElem]->GetNode(k), d) / su2double(nNode);
              ahead += (centre - faceCentre[d]) * inheritedDir.front()[d];
            }
            if (ahead > 0.0) {
              state = {jElem, jFace};
              break;
            }
          }
        }

        const auto iColumn = layer.size();
        for (auto iPoint : group) {
          columnOf[iPoint] = iColumn;
          layerOf[iPoint] = 0;
        }
        layer.push_back(group);
        walkOf.push_back(state);
        dirOf.push_back(inheritedDir);
        depthOf.push_back(0);
        alive.push_back(1);
        isSeeded.push_back(0);
        tierOf.push_back(tier);
        order.push_back(iColumn);
        active.push_back(iColumn);
        nAdopted++;
        ct[P_ADOPTED]++;
      }

      std::fill(tagOut.begin(), tagOut.end(), 0);
      std::fill(tagIn.begin(), tagIn.end(), 0);
      std::fill(dirOut.begin(), dirOut.end(), 0.0);
      std::fill(dirIn.begin(), dirIn.end(), 0.0);
      std::fill(haloClaim.begin(), haloClaim.end(), noColumn);

      unsigned long nAdoptedGlobal = 0;
      SU2_MPI::Allreduce(&nAdopted, &nAdoptedGlobal, 1, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
      if (nAdoptedGlobal == 0) break;
    }
  }

  /*--- Gather each column by layer. ---*/
  const auto nColumn = layer.size();
  vector<vector<vector<unsigned long>>> byLayer(nColumn);
  for (auto iPoint = 0ul; iPoint < nPointFine; ++iPoint) {
    const auto iColumn = columnOf[iPoint];
    if (iColumn == noColumn) continue;
    if (byLayer[iColumn].size() <= layerOf[iPoint]) byLayer[iColumn].resize(layerOf[iPoint] + 1);
    byLayer[iColumn][layerOf[iPoint]].push_back(iPoint);
  }

  auto emitGroup = [&](const vector<unsigned long>& group) {
    nodes->SetChildrenCV(Index_CoarseCV, group);
    for (auto iPoint : group) {
      fineGrid->nodes->SetParentCV(iPoint, Index_CoarseCV);
      if (fineGrid->nodes->GetAgglomerateIndirect(iPoint)) nodes->SetAgglomerateIndirect(Index_CoarseCV, true);
    }
    nodes->SetnChildrenCV(Index_CoarseCV, static_cast<unsigned short>(group.size()));
    return Index_CoarseCV++;
  };

  auto minDepth = std::numeric_limits<unsigned long>::max(), maxDepth = 0ul;
  vector<unsigned long> group;

  /*--- Hand a set of nodes out as coarse CVs, each connected and within the size limit. ---*/
  vector<char> inSet(nPointFine, 0);
  vector<unsigned long> chunk, stack;
  auto emitConnected = [&](const vector<unsigned long>& set) {
    for (auto iPoint : set) inSet[iPoint] = 1;

    for (auto iSeed : set) {
      if (!inSet[iSeed]) continue;
      chunk.clear();
      stack.assign(1, iSeed);
      inSet[iSeed] = 0;

      while (!stack.empty() && (chunk.size() < static_cast<size_t>(maxAgglomSize))) {
        const auto iPoint = stack.back();
        stack.pop_back();
        chunk.push_back(iPoint);
        for (auto jPoint : fineGrid->nodes->GetPoints(iPoint)) {
          if (!inSet[jPoint]) continue;
          if (chunk.size() + stack.size() >= static_cast<size_t>(maxAgglomSize)) break;
          inSet[jPoint] = 0;
          stack.push_back(jPoint);
        }
      }
      /*--- Whatever the cell had no room for waits for the next one. ---*/
      for (auto iPoint : stack) inSet[iPoint] = 1;
      stack.clear();

      emitGroup(chunk);
      ct[P_CVS]++;
      ct[P_COVERED] += chunk.size();
    }
  };

  for (auto iColumn = 0ul; iColumn < nColumn; ++iColumn) {
    const auto& layers = byLayer[iColumn];
    if (layers.empty() || layers[0].empty()) continue;

    ct[P_COLUMNS]++;
    ct[P_PATCH1 + std::min<size_t>(layers[0].size(), 4) - 1]++;
    minDepth = std::min(minDepth, depthOf[iColumn]);
    maxDepth = std::max(maxDepth, depthOf[iColumn]);

    auto iLayer = 0ul;
    if (isSeeded[iColumn]) {
      /*--- The boundary row is a coarse CV of its own, which fixes the footprint above it. ---*/
      const auto baseCV = emitGroup(layers[0]);
      ct[P_CVS]++;
      ct[P_COVERED] += layers[0].size();
      if (depthOf[iColumn] == 0) neverGrewCV.push_back(baseCV);
      iLayer = 1;
    }

    /*--- Above it, consecutive layers are blocked so the coarse cell coarsens by the same ratio
     *    along the column as the patch does across it. ---*/
    while (iLayer < layers.size()) {
      group.clear();
      const auto block = BlockFor(maxAgglomSize, layers[iLayer].size());
      for (auto k = 0ul; (k < block) && (iLayer < layers.size()); ++k) {
        if (!group.empty() && (group.size() + layers[iLayer].size() > static_cast<size_t>(maxAgglomSize))) break;
        group.insert(group.end(), layers[iLayer].begin(), layers[iLayer].end());
        iLayer++;
      }
      /*--- A single layer wider than the limit still has to go somewhere. ---*/
      if (group.empty()) {
        group = layers[iLayer];
        iLayer++;
      }
      emitConnected(group);
    }
  }
  if (minDepth == std::numeric_limits<unsigned long>::max()) minDepth = 0;

  /*--- One line per level, summed over the ranks. Every rank reaches these collectives. ---*/
  unsigned long ctGlobal[P_COUNT] = {0};
  SU2_MPI::Allreduce(ct, ctGlobal, P_COUNT, MPI_UNSIGNED_LONG, MPI_SUM, SU2_MPI::GetComm());
  unsigned long minDepthGlobal = 0, maxDepthGlobal = 0;
  SU2_MPI::Allreduce(&minDepth, &minDepthGlobal, 1, MPI_UNSIGNED_LONG, MPI_MIN, SU2_MPI::GetComm());
  SU2_MPI::Allreduce(&maxDepth, &maxDepthGlobal, 1, MPI_UNSIGNED_LONG, MPI_MAX, SU2_MPI::GetComm());

  if (rank != MASTER_NODE) return "";

  stringstream out;
  out << "  MG level " << iMesh << " paving: " << ctGlobal[P_COLUMNS] << " columns from " << ctGlobal[P_SEEDS]
      << " seeds, " << ctGlobal[P_CVS] << " CVs covering " << ctGlobal[P_COVERED] << " nodes, depth " << minDepthGlobal
      << " to " << maxDepthGlobal << "\n";
  out << "    patches 1/2/3/4 wide: " << ctGlobal[P_PATCH1] << "/" << ctGlobal[P_PATCH2] << "/" << ctGlobal[P_PATCH3]
      << "/" << ctGlobal[P_PATCH4] << ", " << ctGlobal[P_SEED_CURV] << " seeds refused on curvature";
  if (ctGlobal[P_HANDED] != 0)
    out << ", " << ctGlobal[P_HANDED] << " columns offered across a partition, " << ctGlobal[P_ADOPTED] << " adopted, "
        << ctGlobal[P_DROPPED] << " dropped";
  out << "\n";
  return out.str();
}
