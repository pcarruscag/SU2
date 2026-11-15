/*!
 * \file CTrapezoidalMap.hpp
 * \brief Memory-efficient trapezoidal map for 2D lookup table queries,
 *        based on the LUT implementation of P. Gomes (https://github.com/pcarruscag/LUT).
 * \author T. Kiymaz, P. Gomes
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

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <tuple>
#include <utility>
#include <vector>

#include "../basic_types/datatype_structure.hpp"
#include "C2DContainer.hpp"

namespace su2_lut {

using IntT = int32_t;
using RealT = su2double;

/*--- Row-major integer matrices with a compile-time number of columns. ---*/
template <size_t N>
using MatrixNi = C2DContainer<unsigned long, IntT, StorageType::RowMajor, 64, DYNAMIC_SIZE, N>;
using Matrix2i = MatrixNi<2>;
using Matrix3i = MatrixNi<3>;
using VectorInt = std::vector<IntT>;
using VectorReal = std::vector<RealT>;

/*--- The map is defined by the limits of the bands in the x direction and a CSR of
 * the edge IDs in each band, sorted by the edge y position at the band midpoint. ---*/
struct TrapezoidalMap {
  VectorInt offsets, edgeId;
  VectorReal xBands, edgeY;
};

/*!
 * \brief Orders points by ascending x coordinates and updates triangle indices.
 */
inline void ReorderPoints(Matrix3i& triangles, VectorReal& x, VectorReal& y) {
  const IntT nPts = static_cast<IntT>(x.size());

  std::vector<IntT> perm(nPts);
  std::iota(perm.begin(), perm.end(), 0);
  std::sort(perm.begin(), perm.end(),
            [&x, &y](const auto i, const auto j) { return x[i] != x[j] ? x[i] < x[j] : y[i] < y[j]; });

  auto reorder = [nPts, &perm](const auto& v) {
    VectorReal tmp(nPts);
    for (IntT i = 0; i < nPts; ++i) {
      tmp[i] = v[perm[i]];
    }
    return tmp;
  };
  x = reorder(x);
  y = reorder(y);

  std::vector<IntT> invPerm(nPts);
  for (IntT i = 0; i < nPts; ++i) {
    invPerm[perm[i]] = i;
  }
  for (IntT i = 0; i < static_cast<IntT>(triangles.rows()); ++i) {
    for (IntT j = 0; j < 3; ++j) {
      triangles(i, j) = invPerm[triangles(i, j)];
    }
  }
}

/*!
 * \brief Extracts unique edges from triangles. Edges are defined by two point IDs and
 * up to two adjacent triangles (boundary edges have the second triangle ID < 0).
 */
inline void ExtractEdges(const Matrix3i& triangles, Matrix2i& edge_pts, Matrix2i& edgeFaces) {
  std::vector<std::array<IntT, 3>> edges;
  edges.resize(3 * triangles.rows());

  for (IntT iTri = 0; iTri < static_cast<IntT>(triangles.rows()); ++iTri) {
    for (IntT i = 0; i < 3; ++i) {
      const IntT j = (i + 1) % 3;
      const IntT iPt = std::min(triangles(iTri, i), triangles(iTri, j));
      const IntT jPt = std::max(triangles(iTri, i), triangles(iTri, j));
      edges[3 * iTri + i] = {iPt, jPt, iTri};
    }
  }

  /*--- Sort to identify duplicates. ---*/
  std::sort(edges.begin(), edges.end(),
            [](const auto& a, const auto& b) { return a[0] != b[0] ? (a[0] < b[0]) : (a[1] < b[1]); });

  auto isEqual = [](const auto& a, const auto& b) { return a[0] == b[0] && a[1] == b[1]; };

  IntT nEdges = 1;
  for (IntT i = 1; i < static_cast<IntT>(edges.size()); ++i) {
    nEdges += static_cast<IntT>(!isEqual(edges[i], edges[i - 1]));
  }

  edge_pts.resize(nEdges, 2);
  edgeFaces.resize(nEdges, 2);
  IntT pos = 0;

  auto newEdge = [&](const auto& edge) {
    edge_pts(pos, 0) = edge[0];
    edge_pts(pos, 1) = edge[1];
    edgeFaces(pos, 0) = edge[2];
    edgeFaces(pos, 1) = -1;
    ++pos;
  };

  newEdge(edges[0]);
  for (IntT i = 1; i < static_cast<IntT>(edges.size()); ++i) {
    if (isEqual(edges[i], edges[i - 1])) {
      edgeFaces(pos - 1, 1) = edges[i][2];
    } else {
      newEdge(edges[i]);
    }
  }
}

/*!
 * \brief Detects the x bands of the map. One band per unique x coordinate is used unless
 * that would exceed max_bands, in which case equal-width bands are used to limit memory.
 * \return Tuple of (n_bands, x_bands).
 */
inline auto DetectBands(const VectorReal& x, IntT maxBands = 0) {
  if (maxBands <= 0) {
    maxBands = std::min(IntT{5000}, static_cast<IntT>(4.0 * std::sqrt(static_cast<double>(x.size()))));
  }

  IntT nUnique = 1;
  for (IntT i = 1; i < static_cast<IntT>(x.size()); ++i) {
    if (x[i] != x[i - 1]) nUnique++;
  }

  if (nUnique <= maxBands) {
    const IntT nBands = nUnique - 1;
    VectorReal xBands(nUnique);
    IntT pos = 0;
    xBands[pos] = x[0];
    for (IntT i = 1; i < static_cast<IntT>(x.size()); ++i) {
      if (x[i] != xBands[pos]) {
        xBands[++pos] = x[i];
      }
    }
    return std::make_tuple(nBands, std::move(xBands));
  }

  const RealT xMin = x.front();
  const RealT xMax = x.back();
  const RealT bandWidth = (xMax - xMin) / maxBands;

  VectorReal xBands(maxBands + 1);
  for (IntT i = 0; i <= maxBands; ++i) {
    xBands[i] = xMin + i * bandWidth;
  }
  xBands[maxBands] = xMax;

  return std::make_tuple(maxBands, std::move(xBands));
}

/*!
 * \brief Builds the trapezoidal map for a set of edges (points must be ordered by x).
 */
inline void BuildTrapezoidalMap(const Matrix2i& edgePts, const VectorReal& x, const VectorReal& y,
                                TrapezoidalMap& map) {
  auto& xBands = map.xBands;
  auto& offsets = map.offsets;
  auto& edge_id = map.edgeId;
  auto& edge_y = map.edgeY;

  auto clearMap = [&]() {
    xBands.clear();
    offsets.clear();
    edge_id.clear();
    edge_y.clear();
  };

  const auto [n_bands, bands] = DetectBands(x);
  xBands = std::move(bands);

  if (n_bands <= 0) {
    clearMap();
    return;
  }

  auto findBand = [&xBands, nBands = n_bands](RealT xVal) -> IntT {
    auto it = std::lower_bound(xBands.begin(), xBands.end(), xVal);
    const IntT idx = static_cast<IntT>(it - xBands.begin());
    return std::min(std::max(IntT{0}, idx - 1), nBands - 1);
  };

  /*--- Count edges per band. Each edge is stored in every band between the bands of its
   * two endpoints (inclusive), a superset of the bands it overlaps. ---*/
  auto& counts = offsets;
  counts.clear();
  counts.resize(n_bands + 1, 0);

  for (IntT i = 0; i < static_cast<IntT>(edgePts.rows()); ++i) {
    const IntT band0 = findBand(x[edgePts(i, 0)]);
    const IntT band1 = findBand(x[edgePts(i, 1)]);

    for (IntT j = std::min(band0, band1); j <= std::max(band0, band1); ++j) {
      ++counts[j + 1];
    }
  }

  /*--- Convert counts to offsets (CSR format). ---*/
  for (IntT i = 2; i < static_cast<IntT>(offsets.size()); ++i) {
    offsets[i] += offsets[i - 1];
  }

  /*--- Give up (build failure) rather than allocating an excessive amount of memory. ---*/
  const size_t memoryMb = static_cast<size_t>(offsets.back()) * (sizeof(IntT) + sizeof(RealT)) / (1024 * 1024);
  if (memoryMb > 2048) {
    clearMap();
    return;
  }

  edge_id.resize(offsets.back());
  edge_y.resize(offsets.back());
  auto pos = offsets;

  for (IntT iEdge = 0; iEdge < static_cast<IntT>(edgePts.rows()); ++iEdge) {
    const IntT pt0 = edgePts(iEdge, 0);
    const IntT pt1 = edgePts(iEdge, 1);
    const RealT x0 = x[pt0], y0 = y[pt0];
    const RealT x1 = x[pt1], y1 = y[pt1];

    const IntT band0 = findBand(x0);
    const IntT band1 = findBand(x1);

    const RealT dx = x1 - x0;
    const bool vertical = std::abs(SU2_TYPE::GetValue(dx)) < 1e-30;
    const RealT dyDx = vertical ? RealT{0} : (y1 - y0) / dx;

    for (IntT j = std::min(band0, band1); j <= std::max(band0, band1); ++j) {
      edge_id[pos[j]] = iEdge;
      const RealT xMid = (xBands[j] + xBands[j + 1]) / 2;
      edge_y[pos[j]] = vertical ? RealT((y0 + y1) / 2) : RealT(y0 + dyDx * (xMid - x0));
      ++pos[j];
    }
  }

  /*--- Sort the edges in each band by y coordinate. ---*/
  std::vector<std::pair<IntT, RealT>> tmp;
  for (IntT i = 0; i < n_bands; ++i) {
    const IntT begin = offsets[i];
    const IntT end = offsets[i + 1];
    if (begin >= end) continue;

    tmp.resize(end - begin);
    for (auto k = begin; k < end; ++k) {
      tmp[k - begin] = {edge_id[k], edge_y[k]};
    }
    std::sort(tmp.begin(), tmp.end(), [](const auto& a, const auto& b) { return a.second < b.second; });
    for (auto k = begin; k < end; ++k) {
      edge_id[k] = tmp[k - begin].first;
      edge_y[k] = tmp[k - begin].second;
    }
  }
}

/*!
 * \brief Returns the IDs of the edges directly below and above a query point
 * (either ID can be -1 if the point is at a boundary).
 */
inline auto QueryTrapezoidalMap(const TrapezoidalMap& map, const Matrix2i& edgePts, const VectorReal& xCoords,
                                const VectorReal& yCoords, const RealT& x, const RealT& y) {
  if (map.xBands.size() < 2 || map.offsets.empty()) {
    return std::make_pair(IntT{-1}, IntT{-1});
  }

  const auto& xBands = map.xBands;
  const IntT nBands = static_cast<IntT>(xBands.size()) - 1;
  auto it = std::lower_bound(xBands.begin(), xBands.end(), x);
  const IntT d = static_cast<IntT>(it - xBands.begin());
  const IntT bandIdx = std::min(std::max(IntT{0}, d - 1), nBands - 1);

  RealT bestYBelow = -1e300;
  RealT bestYAbove = 1e300;
  IntT edgeBelow = -1;
  IntT edgeAbove = -1;

  const IntT begin = map.offsets[bandIdx];
  const IntT end = map.offsets[bandIdx + 1];

  for (IntT k = begin; k < end; ++k) {
    const IntT eId = map.edgeId[k];

    const IntT p0 = edgePts(eId, 0);
    const IntT p1 = edgePts(eId, 1);
    const RealT x0 = xCoords[p0], y0 = yCoords[p0];
    const RealT x1 = xCoords[p1], y1 = yCoords[p1];

    if (x < std::min(x0, x1) - 1e-10 || x > std::max(x0, x1) + 1e-10) {
      continue;
    }

    /*--- y position of the edge at the query x. ---*/
    RealT edgeYAtX;
    const RealT dx = x1 - x0;
    if (std::abs(SU2_TYPE::GetValue(dx)) < 1e-30) {
      edgeYAtX = (y0 + y1) / 2.0;
    } else {
      edgeYAtX = y0 + (x - x0) / dx * (y1 - y0);
    }

    if (edgeYAtX <= y + 1e-10 && edgeYAtX > bestYBelow) {
      bestYBelow = edgeYAtX;
      edgeBelow = eId;
    }
    if (edgeYAtX >= y - 1e-10 && edgeYAtX < bestYAbove) {
      bestYAbove = edgeYAtX;
      edgeAbove = eId;
    }
  }

  return std::make_pair(edgeBelow, edgeAbove);
}

/*!
 * \brief Returns the IDs of the triangles adjacent to two query edges (up to 4 triangles, when the edges do not
 *        share a triangle), unused entries are -1.
 */
inline auto AdjacentTriangles(const IntT edge0, const IntT edge1, const Matrix2i& edgeFaces) {
  std::array<IntT, 4> tris = {-1, -1, -1, -1};
  IntT pos = 0;

  auto insert = [&tris, &pos](const IntT t) {
    if (t < 0) return;
    for (IntT i = 0; i < pos; ++i) {
      if (t == tris[i]) return;
    }
    tris[pos++] = t;
  };

  auto getTris = [&edgeFaces](const IntT e) {
    if (e < 0) return std::array{IntT{-1}, IntT{-1}};
    return std::array{edgeFaces(e, 0), edgeFaces(e, 1)};
  };

  for (const auto e : {edge0, edge1}) {
    for (const auto t : getTris(e)) {
      insert(t);
    }
  }
  return tris;
}

/*!
 * \brief Computes the barycentric coordinates of point (x_q, y_q) in a triangle.
 */
inline auto TriangleCoords(const IntT iTri, const Matrix3i& triangles, const VectorReal& x, const VectorReal& y,
                           const RealT xQ, const RealT yQ) {
  const IntT p0 = triangles(iTri, 0);
  const IntT p1 = triangles(iTri, 1);
  const IntT p2 = triangles(iTri, 2);

  const RealT x0 = x[p0], y0 = y[p0];
  const RealT x1 = x[p1], y1 = y[p1];
  const RealT x2 = x[p2], y2 = y[p2];

  const RealT dx1 = x1 - x0, dy1 = y1 - y0;
  const RealT dx2 = x2 - x0, dy2 = y2 - y0;

  auto cross = [](const RealT ux, const RealT uy, const RealT vx, const RealT vy) { return ux * vy - uy * vx; };

  const RealT det = cross(dx1, dy1, dx2, dy2);
  if (std::abs(SU2_TYPE::GetValue(det)) < 1e-30) {
    return std::array<RealT, 3>{RealT{0}, RealT{0}, RealT{0}};
  }

  const RealT invDet = 1.0 / det;
  const RealT a = (cross(xQ, yQ, dx2, dy2) - cross(x0, y0, dx2, dy2)) * invDet;
  const RealT b = (cross(x0, y0, dx1, dy1) - cross(xQ, yQ, dx1, dy1)) * invDet;

  return std::array<RealT, 3>{1 - a - b, a, b};
}

/*!
 * \brief Checks if a point is inside a triangle based on its barycentric coordinates.
 */
inline bool InTriangle(const std::array<RealT, 3>& coords, const RealT tol = 0.0) {
  return coords[0] >= -tol && coords[1] >= -tol && coords[2] >= -tol;
}

/*!
 * \brief Finds the triangle containing a point using the trapezoidal map.
 */
inline IntT FindTriangle(const TrapezoidalMap& map, const Matrix3i& triangles, const Matrix2i& edgePts,
                         const Matrix2i& edgeFaces, const VectorReal& x, const VectorReal& y, const RealT xQ,
                         const RealT yQ, std::array<RealT, 3>& baryOut) {
  const auto [e_below, e_above] = QueryTrapezoidalMap(map, edgePts, x, y, xQ, yQ);
  const auto candidates = AdjacentTriangles(e_below, e_above, edgeFaces);

  const RealT tol = 1e-12;
  for (const auto t : candidates) {
    if (t < 0) continue;

    const auto coords = TriangleCoords(t, triangles, x, y, xQ, yQ);
    if (InTriangle(coords, tol)) {
      baryOut = coords;
      return t;
    }
  }

  baryOut = {0.0, 0.0, 0.0};
  return -1;
}

}  // namespace su2_lut

/*!
 * \class CTrapezoidalMap
 * \ingroup LookUpInterp
 * \brief Trapezoidal map for finding the triangle containing a query point in a 2D triangulation.
 */
class CTrapezoidalMap {
 private:
  su2_lut::Matrix3i triangles;
  su2_lut::Matrix2i edgePts, edgeFaces;
  su2_lut::VectorReal xCoords, yCoords;
  su2_lut::TrapezoidalMap map;

  unsigned long nPoints = 0;
  unsigned long nTriangles = 0;

 public:
  CTrapezoidalMap() = default;

  /*!
   * \brief Build the trapezoidal map from a triangulation.
   * \return True on success.
   */
  bool Build(unsigned long numPoints, unsigned long numTriangles, const su2double* x, const su2double* y,
             const unsigned long* connectivity) {
    nPoints = numPoints;
    nTriangles = numTriangles;

    if (numPoints == 0 || numTriangles == 0) return false;

    xCoords.assign(x, x + numPoints);
    yCoords.assign(y, y + numPoints);

    triangles.resize(numTriangles, 3);
    for (size_t i = 0; i < 3 * numTriangles; ++i) {
      triangles.data()[i] = static_cast<su2_lut::IntT>(connectivity[i]);
    }

    su2_lut::ReorderPoints(triangles, xCoords, yCoords);
    su2_lut::ExtractEdges(triangles, edgePts, edgeFaces);
    su2_lut::BuildTrapezoidalMap(edgePts, xCoords, yCoords, map);

    return !map.xBands.empty() && !map.offsets.empty();
  }

  /*!
   * \brief Find the triangle containing a query point.
   * \return True if the point is inside the triangulation.
   */
  bool FindTriangle(su2double x, su2double y, unsigned long& triangleId, std::array<su2double, 3>& baryCoords) const {
    if (nTriangles == 0 || nPoints == 0 || map.xBands.empty()) {
      baryCoords = {0.0, 0.0, 0.0};
      return false;
    }

    std::array<su2_lut::RealT, 3> bary;
    const su2_lut::IntT triId = su2_lut::FindTriangle(map, triangles, edgePts, edgeFaces, xCoords, yCoords, x, y, bary);

    if (triId < 0) return false;

    triangleId = static_cast<unsigned long>(triId);
    baryCoords = {bary[0], bary[1], bary[2]};
    return true;
  }

  /*!
   * \brief Get the memory footprint of the map in MB.
   */
  double GetMemoryFootprint() const {
    const size_t bytes =
        (map.edgeId.size() + map.offsets.size() + edgePts.size() + edgeFaces.size() + triangles.size()) *
            sizeof(su2_lut::IntT) +
        (map.edgeY.size() + map.xBands.size() + xCoords.size() + yCoords.size()) * sizeof(su2_lut::RealT);
    return double(bytes) / (1024.0 * 1024.0);
  }
};
