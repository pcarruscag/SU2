/*!
 * \file graph_toolbox.hpp
 * \brief Functions and classes to build/represent sparse graphs or sparse patterns.
 * \author P. Gomes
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

#include "../code_config.hpp"
#include "../containers/C2DContainer.hpp"
#include "../parallelization/omp_structure.hpp"

#include <set>
#include <vector>
#include <limits>
#include <cassert>
#include <algorithm>
#include <numeric>

/// \addtogroup Graph
/// @{

/*!
 * \enum ConnectivityType
 * \brief In FVM points are connected by the edges (faces) of the grid.
 *        In FEM, two points are connected if they have an element in common.
 */
enum class ConnectivityType { FINITE_VOLUME = 0, FINITE_ELEMENT = 1 };

/*!
 * \class CCompressedSparsePattern
 * \brief A simple class to store adjacency information in a
 * compressed format suitable for sparse matrix operations.
 * If built for row-major storage the inner indices are column indices
 * and the pattern should be used as (row,icol), otherwise as (col,irow).
 */
template <typename Index_t>
class CCompressedSparsePattern {
  static_assert(std::is_integral<Index_t>::value);

 private:
  su2vector<Index_t> mOuterPtr;       /*!< \brief Start positions of the inner indices for each outer index. */
  su2vector<Index_t> mInnerIdx;       /*!< \brief Inner indices of the non zero entries. */
  su2vector<Index_t> mDiagPtr;        /*!< \brief Position of the diagonal entry. */
  su2vector<Index_t> mInnerIdxTransp; /*!< \brief Position of the transpose non zero entries, requires symmetry. */

 public:
  using IndexType = Index_t;

  /*!
   * \brief Type to allow range for loops over inner indices.
   */
  struct CInnerIter {
    const IndexType* const mFirst = nullptr;
    const IndexType* const mLast = nullptr;
    CInnerIter(const IndexType* first, const IndexType* last) : mFirst(first), mLast(last) {}
    const IndexType* begin() const { return mFirst; }
    const IndexType* end() const { return mLast; }
  };

  /*!
   * \brief Default construction.
   */
  CCompressedSparsePattern() = default;

  /*!
   * \brief Construct with default inner indices.
   * \param[in] outerPtrBegin - Start of outer pointers.
   * \param[in] outerPtrEnd - End of outer pointers.
   * \param[in] defaultInnerIdx - Default value for inner indices.
   */
  template <class Iterator>
  CCompressedSparsePattern(Iterator outerPtrBegin, Iterator outerPtrEnd, Index_t defaultInnerIdx) {
    const auto size = outerPtrEnd - outerPtrBegin;
    mOuterPtr.resize(size);
    Index_t k = 0;
    for (auto it = outerPtrBegin; it != outerPtrEnd; ++it) mOuterPtr(k++) = *it;

    mInnerIdx.resize(mOuterPtr(size - 1)) = defaultInnerIdx;
  }

  /*!
   * \brief Construct from rvalue refs.
   * \note This is the most efficient constructor as no data copy occurs.
   * \param[in] outerPtr - Outer index pointers.
   * \param[in] innerIdx - Inner indices.
   */
  CCompressedSparsePattern(su2vector<Index_t>&& outerPtr, su2vector<Index_t>&& innerIdx)
      : mOuterPtr(outerPtr), mInnerIdx(innerIdx) {
    /*--- perform a basic sanity check ---*/
    assert(mInnerIdx.size() == mOuterPtr(mOuterPtr.size() - 1));
  }

  /*!
   * \brief Construct from vector-like objects of any type with
   *        methods "size()" and "data()" (returning a pointer).
   * \param[in] outerPtr - Outer index pointers.
   * \param[in] innerIdx - Inner indices.
   */
  template <class T>
  CCompressedSparsePattern(const T& outerPtr, const T& innerIdx) {
    mOuterPtr.resize(outerPtr.size());
    for (Index_t i = 0; i < outerPtr.size(); ++i) mOuterPtr(i) = outerPtr.data()[i];

    mInnerIdx.resize(innerIdx.size());
    for (Index_t i = 0; i < innerIdx.size(); ++i) mInnerIdx(i) = innerIdx.data()[i];

    /*--- perform a basic sanity check ---*/
    assert(mInnerIdx.size() == mOuterPtr(mOuterPtr.size() - 1));
  }

  /*!
   * \brief Build from a "list of lists" type object
   * \param[in] lil - An object with operator [][] and method "size" e.g. vector<vector<?> >.
   */
  template <class T>
  CCompressedSparsePattern(const T& lil) {
    mOuterPtr.resize(lil.size() + 1);
    mOuterPtr(0) = 0;
    for (Index_t i = 1; i < Index_t(mOuterPtr.size()); ++i) mOuterPtr(i) = mOuterPtr(i - 1) + lil[i - 1].size();

    mInnerIdx.resize(mOuterPtr(lil.size()));
    Index_t k = 0;
    for (Index_t i = 0; i < Index_t(lil.size()); ++i)
      for (Index_t j = 0; j < Index_t(lil[i].size()); ++j) mInnerIdx(k++) = lil[i][j];
  }

  /*!
   * \brief Build a list of pointers to the diagonal entries of the pattern.
   */
  void BuildDiagPtr() {
    if (!mDiagPtr.empty()) return;

    mDiagPtr.resize(GetOuterSize());

    SU2_OMP_PARALLEL_(for schedule(static,roundUpDiv(GetOuterSize(),omp_get_max_threads())))
    for (Index_t k = 0; k < GetOuterSize(); ++k) mDiagPtr(k) = FindInnerIdx(k, k);
    END_SU2_OMP_PARALLEL
  }

  /*!
   * \brief Build a list of pointers to the transpose entries of the pattern, requires symmetry.
   */
  void BuildTransposePtr() {
    if (!mInnerIdxTransp.empty()) return;

    mInnerIdxTransp.resize(GetNumNonZeros());

    SU2_OMP_PARALLEL_(for schedule(static,roundUpDiv(GetOuterSize(),omp_get_max_threads())))
    for (Index_t i = 0; i < GetOuterSize(); ++i) {
      for (Index_t k = mOuterPtr(i); k < mOuterPtr(i + 1); ++k) {
        auto j = mInnerIdx(k);
        mInnerIdxTransp(k) = FindInnerIdx(j, i);
        assert(mInnerIdxTransp(k) != mInnerIdx.size() && "The pattern is not symmetric.");
      }
    }
    END_SU2_OMP_PARALLEL
  }

  /*!
   * \return True if the pattern is empty, i.e. has not been built yet.
   */
  inline bool empty() const { return mOuterPtr.empty() || mInnerIdx.empty(); }

  /*!
   * \return Number of rows/columns.
   */
  inline Index_t GetOuterSize() const { return mOuterPtr.size() - 1; }

  /*!
   * \return Number of non zero entries.
   */
  inline Index_t GetNumNonZeros() const { return mInnerIdx.size(); }

  /*!
   * \param[in] iOuterIdx - Outer index.
   * \return Number of inner indices associated with the outer index.
   */
  inline Index_t GetNumNonZeros(Index_t iOuterIdx) const { return mOuterPtr(iOuterIdx + 1) - mOuterPtr(iOuterIdx); }

  /*!
   * \param[in] iOuterIdx - Outer index.
   * \param[in] iNonZero - Relative position of the inner index.
   * \return The index of the i'th inner index associated with the outer index.
   */
  inline Index_t GetInnerIdx(Index_t iOuterIdx, Index_t iNonZero) const {
    assert(iNonZero >= 0 && iNonZero < GetNumNonZeros(iOuterIdx));
    return mInnerIdx(mOuterPtr(iOuterIdx) + iNonZero);
  }

  /*!
   * \param[in] iOuterIdx - Outer index.
   * \param[in] iNonZero - Relative position of the inner index.
   * \return The index of the i'th inner index associated with the outer index.
   */
  inline Index_t& GetInnerIdx(Index_t iOuterIdx, Index_t iNonZero) {
    assert(iNonZero >= 0 && iNonZero < GetNumNonZeros(iOuterIdx));
    return mInnerIdx(mOuterPtr(iOuterIdx) + iNonZero);
  }

  /*!
   * \param[in] iOuterIdx - Outer index.
   * \return Iterator to inner dimension to use in range for loops.
   */
  inline CInnerIter GetInnerIter(Index_t iOuterIdx) const {
    return CInnerIter(mInnerIdx.data() + mOuterPtr(iOuterIdx), mInnerIdx.data() + mOuterPtr(iOuterIdx + 1));
  }

  /*!
   * \param[in] iOuterIdx - Outer index (row/col).
   * \param[in] iInnerIdx - Inner index (col/row).
   * \return Absolute position of non zero entry (iOuterIdx,iInnerIdx),
   *         or NNZ if position does not belong to the pattern.
   */
  inline Index_t FindInnerIdx(Index_t iOuterIdx, Index_t iInnerIdx) const {
    for (Index_t k = mOuterPtr(iOuterIdx); k < mOuterPtr(iOuterIdx + 1); ++k)
      if (mInnerIdx(k) == iInnerIdx) return k;
    return mInnerIdx.size();
  }

  /*!
   * \param[in] iOuterIdx - Outer index (row/col).
   * \param[in] iInnerIdx - Inner index (col/row).
   * \return True if (iOuterIdx,iInnerIdx) exists, i.e. is non zero.
   */
  inline bool IsNonZero(Index_t iOuterIdx, Index_t iInnerIdx) const {
    return FindInnerIdx(iOuterIdx, iInnerIdx) < mInnerIdx.size();
  }

  /*!
   * \param[in] iOuterIdx - Outer index (row/col).
   * \param[in] iInnerIdx - Inner index (col/row).
   * \return Absolute position of non zero entry (iOuterIdx,iInnerIdx).
   * \note This method is only safe if the entry exists.
   */
  inline Index_t QuickFindInnerIdx(Index_t iOuterIdx, Index_t iInnerIdx) const {
    assert(IsNonZero(iOuterIdx, iInnerIdx) && "Error, j does not belong to NZ(i).");
    Index_t k = mOuterPtr(iOuterIdx);
    while (mInnerIdx(k) != iInnerIdx) ++k;
    return k;
  }

  /*!
   * \param[in] iDiagIdx - Diagonal index (row == col).
   * \return Absolute position of the diagonal entry.
   */
  inline Index_t GetDiagPtr(Index_t iDiagIdx) const { return mDiagPtr(iDiagIdx); }

  /*!
   * \return Raw pointer to the outer pointer vector.
   */
  inline const Index_t* OuterPtr() const {
    assert(!empty() && "Sparse pattern has not been built.");
    return mOuterPtr.data();
  }

  /*!
   * \return Raw pointer to the inner index vector.
   */
  inline const Index_t* InnerIdx() const {
    assert(!empty() && "Sparse pattern has not been built.");
    return mInnerIdx.data();
  }

  /*!
   * \return Raw pointer to the inner index vector, offset for a given outer index.
   */
  inline const Index_t* InnerIdx(Index_t iOuterIdx) const {
    assert(!empty() && "Sparse pattern has not been built.");
    return mInnerIdx.data() + mOuterPtr(iOuterIdx);
  }

  /*!
   * \return Raw pointer to the diagonal pointer vector.
   */
  inline const Index_t* DiagPtr() const {
    assert(!mDiagPtr.empty() && "Diagonal map has not been built.");
    return mDiagPtr.data();
  }

  /*!
   * \return Raw pointer to the transpose pointer vector.
   */
  inline const su2vector<Index_t>& TransposePtr() const {
    assert(!mInnerIdxTransp.empty() && "Transpose map has not been built.");
    return mInnerIdxTransp;
  }

  /*!
   * \return The minimum inner index.
   */
  Index_t GetMinInnerIdx() const {
    Index_t idx = std::numeric_limits<Index_t>::max();
    for (Index_t k = 0; k < mInnerIdx.size(); ++k) idx = std::min(idx, mInnerIdx(k));
    return idx;
  }

  /*!
   * \return The maximum inner index.
   */
  Index_t GetMaxInnerIdx() const {
    Index_t idx = std::numeric_limits<Index_t>::min();
    for (Index_t k = 0; k < mInnerIdx.size(); ++k) idx = std::max(idx, mInnerIdx(k));
    return idx;
  }
};

/*!
 * \brief Alias a type of container as the edge map class, this is a N by 2 container
 *        that maps the two sparse entries referenced by an edge (ij and ji) to two
 *        non zero entries of a sparse pattern.
 */
template <typename Index_t>
using CEdgeToNonZeroMap = C2DContainer<unsigned long, Index_t, StorageType::RowMajor, 64, DYNAMIC_SIZE, 2>;

using CCompressedSparsePatternUL = CCompressedSparsePattern<su2uint>;
using CCompressedSparsePatternL = CCompressedSparsePattern<su2int>;
using CEdgeToNonZeroMapUL = CEdgeToNonZeroMap<su2uint>;

/*!
 * \brief Build a sparse pattern from geometry information, of type FVM or FEM,
 *        for a given fill-level. At fill-level N, the immediate neighbors of the
 *        points in level N-1 are also considered neighbors of the base point.
 *        The resulting pattern is that of A^{N+1} where A is the sparse matrix
 *        of immediate neighbors.
 * \note Algorithm is equivalent to the implementation by F. Palacios,
 *       A. Bueno, and T. Economon from CSysMatrix.
 * \param[in] geometry - Definition of the grid.
 * \param[in] type - Of connectivity.
 * \param[in] fillLvl - Target degree of neighborhood (immediate neighbors always added).
 * \return Compressed-Storage-Row sparse pattern.
 */
template <class Geometry_t, typename Index_t>
CCompressedSparsePattern<Index_t> BuildCSRPattern(Geometry_t& geometry, ConnectivityType type, Index_t fillLvl) {
  Index_t nPoint = geometry.GetnPoint();

  std::vector<Index_t> outerPtr(nPoint + 1);
  std::vector<Index_t> innerIdx;
  innerIdx.reserve(nPoint);  // at least this much space is needed

  for (Index_t iPoint = 0; iPoint < nPoint; ++iPoint) {
    /*--- Inner indices for iPoint start here. ---*/
    outerPtr[iPoint] = innerIdx.size();

    /*--- Use a set to avoid duplication and keep ascending order. ---*/
    std::set<Index_t> neighbors;

    /*--- Insert base point. ---*/
    neighbors.insert(iPoint);

    /*--- Neighbors added in previous level. ---*/
    std::set<Index_t> addedNeighbors(neighbors);

    for (Index_t iLevel = 0;; ++iLevel) {
      /*--- New points added in this level. ---*/
      std::set<Index_t> newNeighbors;

      /*--- For each point previously added, add its level 0
       *    neighbors, not duplicating any existing neighbor. ---*/
      for (auto jPoint : addedNeighbors) {
        if (type == ConnectivityType::FINITE_VOLUME) {
          /*--- For FVM we know the neighbors of point j directly. ---*/
          for (Index_t kPoint : geometry.nodes->GetPoints(jPoint))
            if (neighbors.count(kPoint) == 0)  // no duplication
              newNeighbors.insert(kPoint);
        } else  // FiniteElement
        {
          /*--- For FEM we need the nodes of all elements that contain point j. ---*/
          for (auto iElem : geometry.nodes->GetElems(jPoint)) {
            auto elem = geometry.elem[iElem];

            for (unsigned short iNode = 0; iNode < elem->GetnNodes(); ++iNode) {
              Index_t kPoint = elem->GetNode(iNode);

              if (neighbors.count(kPoint) == 0)  // no duplication
                newNeighbors.insert(kPoint);
            }
          }
        }
      }

      neighbors.insert(newNeighbors.begin(), newNeighbors.end());

      if (iLevel >= fillLvl) break;

      /*--- For the next level we get the neighbours of the new points. ---*/
      addedNeighbors = newNeighbors;
    }

    /*--- Store final sparse pattern for iPoint. ---*/
    innerIdx.insert(innerIdx.end(), neighbors.begin(), neighbors.end());
  }
  outerPtr.back() = innerIdx.size();

  /*--- Return pattern as CCompressedSparsePattern object. ---*/
  return CCompressedSparsePattern<Index_t>(outerPtr, innerIdx);
}

/*!
 * \brief Extract the strictly-lower part of a symmetric compressed sparse pattern.
 *        For each row i, the lower entries are those at positions [outerPtr[i], diagPtr[i]).
 * \param[in] csr - Full symmetric pattern with diagonal pointer already built.
 * \return Strictly-lower CSR pattern.
 */
template <typename Index_t>
CCompressedSparsePattern<Index_t> BuildLowerPattern(const CCompressedSparsePattern<Index_t>& csr) {
  assert(!csr.empty());
  const auto nPoint = csr.GetOuterSize();
  const auto* outerPtr = csr.OuterPtr();
  const auto* innerIdx = csr.InnerIdx();
  const auto* diagPtr = csr.DiagPtr();

  su2vector<Index_t> outerPtrL(nPoint + 1);
  outerPtrL(0) = 0;
  for (auto i = 0ul; i < nPoint; ++i) outerPtrL(i + 1) = outerPtrL(i) + static_cast<Index_t>(diagPtr[i] - outerPtr[i]);

  su2vector<Index_t> innerIdxL(outerPtrL(nPoint));
  Index_t k = 0;
  for (auto i = 0ul; i < nPoint; ++i)
    for (auto p = outerPtr[i]; p < diagPtr[i]; ++p) innerIdxL(k++) = innerIdx[p];

  return CCompressedSparsePattern<Index_t>(std::move(outerPtrL), std::move(innerIdxL));
}

/*!
 * \brief Extract the strictly-upper part of a symmetric compressed sparse pattern.
 *        For each row i, the upper entries are those at positions (diagPtr[i], outerPtr[i+1]).
 * \param[in] csr - Full symmetric pattern with diagonal pointer already built.
 * \return Strictly-upper CSR pattern.
 */
template <typename Index_t>
CCompressedSparsePattern<Index_t> BuildUpperPattern(const CCompressedSparsePattern<Index_t>& csr) {
  assert(!csr.empty());
  const auto nPoint = csr.GetOuterSize();
  const auto* outerPtr = csr.OuterPtr();
  const auto* innerIdx = csr.InnerIdx();
  const auto* diagPtr = csr.DiagPtr();

  su2vector<Index_t> outerPtrU(nPoint + 1);
  outerPtrU(0) = 0;
  for (auto i = 0ul; i < nPoint; ++i)
    outerPtrU(i + 1) = outerPtrU(i) + static_cast<Index_t>(outerPtr[i + 1] - diagPtr[i] - 1);

  su2vector<Index_t> innerIdxU(outerPtrU(nPoint));
  Index_t k = 0;
  for (auto i = 0ul; i < nPoint; ++i)
    for (auto p = diagPtr[i] + 1; p < outerPtr[i + 1]; ++p) innerIdxU(k++) = innerIdx[p];

  return CCompressedSparsePattern<Index_t>(std::move(outerPtrU), std::move(innerIdxU));
}

/*!
 * \brief Build bijective maps between strictly-lower (L) and strictly-upper (U) non-zero entries
 *        that are each other's transposes. Requires a symmetric pattern.
 *        l_to_u[k_l] = k_u such that U-entry k_u is the transpose of L-entry k_l, and vice-versa.
 * \param[in] patternL - Strictly-lower CSR pattern.
 * \param[in] patternU - Strictly-upper CSR pattern.
 * \param[out] lToU - For each L-entry index, the U-entry index of its transpose.
 * \param[out] uToL - For each U-entry index, the L-entry index of its transpose.
 */
template <typename Index_t>
void BuildLUTransposeMaps(const CCompressedSparsePattern<Index_t>& patternL,
                          const CCompressedSparsePattern<Index_t>& patternU, su2vector<Index_t>& lToU,
                          su2vector<Index_t>& uToL) {
  const auto nnzL = patternL.GetNumNonZeros();
  const auto nnzU = patternU.GetNumNonZeros();
  assert(nnzL == nnzU && "L and U must have the same NNZ (symmetric pattern).");

  lToU.resize(nnzL);
  uToL.resize(nnzU);

  for (Index_t i = 0; i < patternL.GetOuterSize(); ++i) {
    for (Index_t kL = patternL.OuterPtr()[i]; kL < patternL.OuterPtr()[i + 1]; ++kL) {
      const Index_t j = patternL.InnerIdx()[kL];            // j < i (strictly lower)
      const Index_t kU = patternU.QuickFindInnerIdx(j, i);  // (j,i) is in U since j<i
      lToU(kL) = kU;
      uToL(kU) = kL;
    }
  }
}

/*!
 * \brief Create the natural coloring (equivalent to the normal sequential loop
 *        order) for a given number of inner indexes.
 * \note This is to reduce overhead in "OpenMP-ready" code when only 1 thread is used.
 * \param[in] numInnerIndexes - Number of indexes that are to be colored.
 * \return Natural (sequential) coloring of the inner indices.
 */
template <class T = CCompressedSparsePatternUL, class Index_t = typename T::IndexType>
T CreateNaturalColoring(Index_t numInnerIndexes) {
  /*--- One color. ---*/
  su2vector<Index_t> outerPtr(2);
  outerPtr(0) = 0;
  outerPtr(1) = numInnerIndexes;

  /*--- Containing all indexes in ascending order. ---*/
  su2vector<Index_t> innerIdx(numInnerIndexes);
  std::iota(innerIdx.data(), innerIdx.data() + numInnerIndexes, 0);

  return T(std::move(outerPtr), std::move(innerIdx));
}

/*!
 * \brief Color contiguous groups of outer indices of a sparse pattern such that
 *        within each color, any two groups do not have inner indices in common.
 * \note  Within a group, two outer indices will generally have common inner indices.
 *        The coloring is returned as a compressed sparse pattern where the colors
 *        are outer indices, and the outer indices of the input pattern are the
 *        inner indices of the coloring. A simple greedy algorithm is used.
 *        Using a sparse pattern as input allows "anything" to be colored e.g.
 *        FVM edges, FEM elements, the rows/columns of a sparse matrix, etc.
 * \note  The worst that can happen in this method is needing an unreasonable number
 *        of colors, or too much memory due to a large range of the inner indices.
 *        The last two template parameters limit both, in case of failure an empty
 *        pattern is returned.
 * \param[in] pattern - Sparse pattern to be colored.
 * \param[in] groupSize - Size of the outer index groups, default 1.
 * \param[in] includeOuterIdx - If the outer indices are the same type of entity as
 *            the inner indices this must be true. For example, when both are point
 *            indices, i.e. the pattern is the adjacency matrix.
 * \param[in] balanceColors - Try to balance number of indexes per color,
 *            tends to result in worse locality (thus false by default).
 * \param[out] indexColor - Optional, vector with colors given to the outer indices.
 * \return Coloring in the same type of the input pattern.
 */
template <typename Color_t = unsigned char, size_t MaxColors = 255, size_t MaxMB = 128, class T>
T ColorSparsePattern(const T& pattern, size_t groupSize = 1, bool includeOuterIdx = false, bool balanceColors = false,
                     std::vector<Color_t>* indexColor = nullptr) {
  static_assert(std::is_integral<Color_t>::value);
  static_assert(std::numeric_limits<Color_t>::max() >= MaxColors);

  using Index_t = typename T::IndexType;

  const Index_t grpSz = groupSize;
  const Index_t nOuter = pattern.GetOuterSize();

  /*--- Trivial case. ---*/
  if (groupSize >= nOuter) return CreateNaturalColoring(nOuter);

  const Index_t minIdx = pattern.GetMinInnerIdx();
  const Index_t nInner = pattern.GetMaxInnerIdx() + 1 - minIdx;

  /*--- Check the max memory condition (<< 23 is to count bits). ---*/
  if (size_t(nInner) > (MaxMB << 23)) return T();

  /*--- Vector with the color given to each outer index. ---*/
  std::vector<Color_t> idxColor(nOuter);

  /*--- Start with one color, with no indices assigned. ---*/
  std::vector<Index_t> colorSize(1, 0);
  Color_t nColor = 1;

  {
    /*--- For each color keep track of the inner indices that are in it. ---*/
    std::vector<std::vector<bool>> innerInColor;
    innerInColor.emplace_back(nInner, false);

    /*--- Order in which we look for space in the colors to insert a new group. ---*/
    std::vector<Color_t> searchOrder(MaxColors);

    auto outerPtr = pattern.OuterPtr();
    auto innerIdx = pattern.InnerIdx();

    for (Index_t iOuter = 0; iOuter < nOuter; iOuter += grpSz) {
      Index_t grpEnd = std::min(iOuter + grpSz, nOuter);

      searchOrder.resize(nColor);
      std::iota(searchOrder.begin(), searchOrder.end(), 0);

      /*--- Balance sizes by looking for space in smaller colors first. ---*/
      if (balanceColors) {
        std::sort(searchOrder.begin(), searchOrder.end(),
                  [&colorSize](Color_t a, Color_t b) { return colorSize[a] < colorSize[b]; });
      }

      auto it = searchOrder.begin();

      for (; it != searchOrder.end(); ++it) {
        bool free = true;
        if (includeOuterIdx) {
          for (Index_t k = iOuter; k < grpEnd && free; ++k) {
            free = !innerInColor[*it][k];
          }
        }
        /*--- Traverse entire group as a large outer index. ---*/
        for (Index_t k = outerPtr[iOuter]; k < outerPtr[grpEnd] && free; ++k) {
          free = !innerInColor[*it][innerIdx[k] - minIdx];
        }
        /*--- If none of the inner indices in the group appears in
         *    this color yet, it is assigned to the group. ---*/
        if (free) break;
      }

      Color_t color;

      if (it != searchOrder.end()) {
        /*--- Found a free color. ---*/
        color = *it;
      } else {
        /*--- No color was free, make space for a new one. ---*/
        color = nColor++;
        if (nColor == MaxColors) return T();
        colorSize.push_back(0);
        innerInColor.emplace_back(nInner, false);
      }

      /*--- Assign color to group. ---*/
      for (Index_t k = iOuter; k < grpEnd; ++k) idxColor[k] = color;

      /*--- Mark the inner indices of the group as belonging to the color. ---*/
      for (Index_t k = outerPtr[iOuter]; k < outerPtr[grpEnd]; ++k) {
        innerInColor[color][innerIdx[k] - minIdx] = true;
      }

      /*--- Update count for the assigned color. ---*/
      colorSize[color] += grpEnd - iOuter;
    }
  }  // matrix of bools goes out of scope

  /*--- Compress the coloring information. ---*/

  su2vector<Index_t> colorPtr(nColor + 1);
  colorPtr(0) = 0;
  su2vector<Index_t> outerIdx(nOuter);

  Index_t k = 0;
  for (Color_t color = 0; color < nColor; ++color) {
    colorPtr(color + 1) = colorPtr(color) + colorSize[color];

    for (Index_t iOuter = 0; iOuter < nOuter; ++iOuter)
      if (idxColor[iOuter] == color) outerIdx(k++) = iOuter;
  }

  /*--- Optional return of the direct color information. ---*/
  if (indexColor) *indexColor = std::move(idxColor);

  /*--- Move compressed coloring into result pattern instance. ---*/
  return T(std::move(colorPtr), std::move(outerIdx));
}

/*!
 * \brief A way to represent one grid color that allows range-for syntax.
 */
template <typename T = su2uint>
struct GridColor {
  static_assert(std::is_integral<T>::value);

  const T size;
  T groupSize;
  const T* const indices;

  GridColor(const T* idx = nullptr, T sz = 0, T grp = 0) : size(sz), groupSize(grp), indices(idx) {}

  inline const T* begin() const { return indices; }
  inline const T* end() const { return indices + size; }
};

/*!
 * \brief A way to represent natural coloring {0,1,2,...,size-1} with zero
 * overhead (behaves like looping with an integer index, after optimization...).
 */
template <typename T = su2uint>
struct DummyGridColor {
  static_assert(std::is_integral<T>::value);

  T size;
  struct {
    inline T operator[](T i) const { return i; }
  } indices;

  DummyGridColor(T sz = 0) : size(sz) {}

  struct IteratorLikeInt {
    T i;
    inline IteratorLikeInt(T pos = 0) : i(pos) {}
    inline IteratorLikeInt& operator++() {
      ++i;
      return *this;
    }
    inline IteratorLikeInt operator++(int) {
      auto j = i++;
      return IteratorLikeInt(j);
    }
    inline T operator*() const { return i; }
    inline T operator->() const { return i; }
    inline bool operator==(const IteratorLikeInt& other) const { return i == other.i; }
    inline bool operator!=(const IteratorLikeInt& other) const { return i != other.i; }
  };
  inline IteratorLikeInt begin() const { return IteratorLikeInt(0); }
  inline IteratorLikeInt end() const { return IteratorLikeInt(size); }
};

/*!
 * \brief Computes the efficiency of a grid coloring for given number of threads and chunk size.
 */
template <class SparsePattern>
su2double ColoringEfficiency(const SparsePattern& coloring, int numThreads, int chunkSize) {
  using Index_t = typename SparsePattern::IndexType;

  /*--- Ideally compute time is proportional to total work over number of threads. ---*/
  su2double ideal = coloring.GetNumNonZeros() / su2double(numThreads);

  /*--- In practice the total work is quantized first by colors and then by chunks. ---*/
  Index_t real = 0;
  for (Index_t color = 0; color < coloring.GetOuterSize(); ++color)
    real += chunkSize * roundUpDiv(roundUpDiv(coloring.GetNumNonZeros(color), chunkSize), numThreads);

  return ideal / real;
}

/*!
 * \brief Compute the levels for the lower part of a sparse pattern.
 * For example, corresponding to the dependencies of forward substitution.
 */
template <class T>
T ComputeLevels(const T& pattern) {
  using Index = typename T::IndexType;

  std::vector<std::vector<Index>> levels;
  {
    const auto n = pattern.GetOuterSize();
    su2vector<int> level(n);
    for (Index i = 0; i < n; ++i) {
      level(i) = 0;
      for (const auto j : pattern.GetInnerIter(i)) {
        if (j >= i) continue;
        level(i) = std::max(level(i), level(j) + 1);
      }
      if (static_cast<std::size_t>(level(i) + 1) > levels.size()) {
        levels.emplace_back();
      }
      levels[level(i)].push_back(i);
    }
  }
  return T(levels);
}

/// @}
