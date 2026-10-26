/*!
 * \file container_decorators.hpp
 * \brief Collection of small classes that decorate C2DContainer to
 * augment its functionality, e.g. give it extra dimensions.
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

#include "C2DContainer.hpp"

/// \addtogroup Containers
/// @{

/*!
 * \brief Class to represent a matrix (without owning the data, this just wraps a pointer).
 */
template <class T>
class CMatrixView {
 public:
  using Scalar = typename std::remove_const<T>::type;
  using Index = unsigned long;

 private:
  T* mPtr;
  Index mCols;

 public:
  CMatrixView(T* ptr = nullptr, Index cols = 0) : mPtr(ptr), mCols(cols) {}

  template <class U>
  friend class CMatrixView;
  template <class U>
  CMatrixView(const CMatrixView<U>& other) : mPtr(other.mPtr), mCols(other.mCols) {}

  explicit CMatrixView(su2matrix<Scalar>& mat) : mPtr(mat.data()), mCols(mat.cols()) {}

  template <class U = T, su2enable_if<std::is_const<U>::value> = 0>
  explicit CMatrixView(const su2matrix<Scalar>& mat) : mPtr(mat.data()), mCols(mat.cols()) {}

  const Scalar* operator[](Index i) const noexcept { return &mPtr[i * mCols]; }
  const Scalar& operator()(Index i, Index j) const noexcept { return mPtr[i * mCols + j]; }

  /*!
   * \brief Return copy of data in a static size container (see C2DContainer::get).
   * \param[in] i - Row of the view (e.g. point index, whole-mesh usage).
   * \param[in] start - Starting column to copy the data (amount determined by container size).
   */
  template <class StaticContainer>
  StaticContainer get(Index i, Index start = 0) const noexcept {
    constexpr size_t size = StaticContainer::STATIC_SIZE;
    static_assert(size, "This method requires a static output type.");
    StaticContainer ret;
    for (size_t k = 0; k < size; ++k) ret.data()[k] = mPtr[i * mCols + start + k];
    return ret;
  }

  /*!
   * \brief SIMD gather version of get, one row per lane.
   */
  template <class StaticContainer, class U, size_t N>
  StaticContainer get(simd::Array<U, N> i, Index start = 0) const noexcept {
    constexpr size_t size = StaticContainer::StaticSize;
    static_assert(size, "This method requires a static output type.");
    StaticContainer ret;
    for (size_t lane = 0; lane < N; ++lane)
      for (size_t k = 0; k < size; ++k) ret.data()[k][lane] = mPtr[i[lane] * mCols + start + k];
    return ret;
  }

  template <class U = T, su2enable_if<!std::is_const<U>::value> = 0>
  Scalar* operator[](Index i) noexcept {
    return &mPtr[i * mCols];
  }

  template <class U = T, su2enable_if<!std::is_const<U>::value> = 0>
  Scalar& operator()(Index i, Index j) noexcept {
    return mPtr[i * mCols + j];
  }

  friend CMatrixView operator+(CMatrixView mv, Index incr) { return CMatrixView(mv[incr], mv.mCols); }
};

/*!
 * \class C3DContainerDecorator
 * \brief Decorate a matrix type (Storage) with 3 dimensions.
 */
template <class Storage>
class C3DContainerDecorator {
  static_assert(!Storage::IS_VECTOR, "Storage type must be a matrix.");
  static_assert(Storage::IS_ROW_MAJOR, "Storage type must be row major.");

 public:
  using Scalar = typename Storage::Scalar;
  using Index = typename Storage::Index;
  static constexpr bool IS_ROW_MAJOR = true;
  static constexpr bool IS_COLUMN_MAJOR = false;

  using Matrix = CMatrixView<Scalar>;
  using ConstMatrix = CMatrixView<const Scalar>;

  using CInnerIter = typename Storage::CInnerIter;
  template <class T, size_t N>
  using CInnerIterGather = typename Storage::template CInnerIterGather<simd::Array<T, N> >;

 private:
  Storage mStorage;
  Index mInnerSz;

 public:
  C3DContainerDecorator() = default;

  C3DContainerDecorator(Index length, Index rows, Index cols, Scalar value = 0) noexcept {
    resize(length, rows, cols, value);
  }

  void resize(Index length, Index rows, Index cols, Scalar value = 0) noexcept {
    mInnerSz = cols;
    mStorage.resize(length, rows * cols) = value;
  }

  /*!
   * \brief Container sizes.
   */
  Index size() const noexcept { return mStorage.size(); }
  Index Length() const noexcept { return mStorage.rows(); }
  Index rows() const noexcept { return mStorage.cols() / mInnerSz; }
  Index cols() const noexcept { return mInnerSz; }

  /*!
   * \brief Element-wise access.
   */
  Scalar& operator()(Index i, Index j, Index k) noexcept { return mStorage(i, j * mInnerSz + k); }
  const Scalar& operator()(Index i, Index j, Index k) const noexcept { return mStorage(i, j * mInnerSz + k); }

  /*!
   * \brief Matrix access.
   */
  Matrix operator[](Index i) noexcept { return Matrix(mStorage[i], mInnerSz); }
  ConstMatrix operator[](Index i) const noexcept { return ConstMatrix(mStorage[i], mInnerSz); }

  /*!
   * \brief Matrix access with an offset.
   */
  Matrix operator()(Index i, Index j) noexcept { return Matrix(mStorage[i] + j * mInnerSz, mInnerSz); }
  ConstMatrix operator()(Index i, Index j) const noexcept { return ConstMatrix(mStorage[i] + j * mInnerSz, mInnerSz); }

  /*!
   * \brief Get a scalar iterator to the inner-most dimension of the container.
   */
  FORCEINLINE CInnerIter InnerIter(Index i, Index j) const noexcept {
    return CInnerIter(&mStorage(i, j * mInnerSz), 1);
  }

  /*!
   * \brief Get a SIMD gather iterator to the inner-most dimension of the container.
   */
  template <class T, size_t N>
  FORCEINLINE CInnerIterGather<T, N> InnerIter(simd::Array<T, N> i, Index j) const noexcept {
    return CInnerIterGather<T, N>(mStorage.data(), 1, i * mStorage.cols() + j * mInnerSz);
  }

  /*!
   * \brief Return copy of data in a static size container (see C2DContainer::get).
   * \param[in] i - Outer index.
   * \param[in] j - Starting middle index for the copy (amount determined by container size).
   */
  template <class StaticContainer, class Int>
  FORCEINLINE StaticContainer get(Int i, Index j = 0) const noexcept {
    return mStorage.template get<StaticContainer>(i, j * mInnerSz);
  }

  /*!
   * \brief Raw data access, for Python wrapper.
   */
  FORCEINLINE Scalar* data() { return mStorage.data(); }
};

/*!
 * \brief Some typedefs for 3D containers
 */
using C3DIntMatrix = C3DContainerDecorator<su2matrix<unsigned long> >;
using C3DDoubleMatrix = C3DContainerDecorator<su2activematrix>;
using CVectorOfMatrix = C3DDoubleMatrix;

/*!
 * \class C2DDummyLastView
 * \brief Helper class, adds dummy trailing dimension to a reference of a
 *        vector object making it a dummy matrix.
 * \note The constness of the object is derived from the template type, but
 *       we allways keep a reference, never a copy of the associated vector.
 */
template <class T>
struct C2DDummyLastView {
  static_assert(T::IsVector, "This class decorates vectors.");
  using Index = typename T::Index;
  using Scalar = typename T::Scalar;

  T& data;

  C2DDummyLastView() = delete;

  C2DDummyLastView(T& ref) : data(ref) {}

  template <class U = T, su2enable_if<!std::is_const<U>::value> = 0>
  Scalar& operator()(Index i, Index) noexcept {
    return data(i);
  }

  const Scalar& operator()(Index i, Index) const noexcept { return data(i); }
};

/*!
 * \class C3DDummyMiddleView
 * \brief Helper class, adds dummy middle dimension to a reference of a
 *        matrix object making it a dummy 3D array.
 * \note The constness of the object is derived from the template type, but
 *       we allways keep a reference, never a copy of the associated matrix.
 */
template <class T>
struct C3DDummyMiddleView {
  static_assert(!T::IsVector, "This class decorates matrices.");
  using Index = typename T::Index;
  using Scalar = typename T::Scalar;

  T& data;

  C3DDummyMiddleView() = delete;

  C3DDummyMiddleView(T& ref) : data(ref) {}

  template <class U = T, su2enable_if<!std::is_const<U>::value> = 0>
  Scalar& operator()(Index i, Index, Index k) noexcept {
    return data(i, k);
  }

  const Scalar& operator()(Index i, Index, Index k) const noexcept { return data(i, k); }
};

/*--- Helper functions to allocate containers of containers. ---*/

/*!
 * \brief Allocate a vector of varying-size vectors and initialize with some value.
 * \param[in] m - the first index is >=0 and < M
 * \param[in] n - the second index is >=0 and < N[first index]
 * \param[in,out] x - the vector of vectors
 * \param[in] val - the value for initialization, default is 0
 * \tparam IndexVector - type of N
 * \tparam VectorOfVector - type of X
 */
template <class IndexVector, class VectorOfVector, class Scalar = int>
inline void AllocVectorOfVectors(size_t m, const IndexVector& n, VectorOfVector& capX, Scalar val = 0) {
  capX.resize(m);
  for (size_t i = 0; i < m; ++i) {
    capX[i].resize(n[i]);
    for (auto& x : capX[i]) x = val;
  }
}

/*!
 * \overload Deduce outer size from index vector.
 */
template <class IndexVector, class VectorOfVector, class Scalar = int>
inline void AllocVectorOfVectors(const IndexVector& n, VectorOfVector& x, Scalar val = 0) {
  auto m = n.size();
  AllocVectorOfVectors(m, n, x, val);
}

/*!
 * \brief Allocate a vector of matrices with varying row count, and initialize with some value.
 * \param[in] m - the first index is >=0 and < M
 * \param[in] n - the second index is >=0 and < N[first index]
 * \param[in] p - the third index is >=0 and < P
 * \param[in,out] x - the vector of matrices
 * \param[in] val - the value for initialization, default is 0
 * \tparam IndexVector - type of N
 * \tparam VectorOfMatrix - type of X
 */
template <class IndexVector, class VectorOfMatrix, class Scalar = int>
inline void AllocVectorOfMatrices(size_t m, const IndexVector& n, size_t p, VectorOfMatrix& capX, Scalar val = 0) {
  capX.resize(m);
  for (size_t i = 0; i < m; ++i) {
    capX[i].resize(n[i], p);
    for (auto& x : capX[i]) x = val;
  }
}

/*!
 * \overload Deduce outer size from index vector.
 */
template <class IndexVector, class VectorOfMatrix, class Scalar = int>
inline void AllocVectorOfMatrices(const IndexVector& n, size_t p, VectorOfMatrix& x, Scalar val = 0) {
  auto m = n.size();
  AllocVectorOfMatrices(m, n, p, x, val);
}

/// @}
