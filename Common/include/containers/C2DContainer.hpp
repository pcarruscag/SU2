/*!
 * \file C2DContainer.hpp
 * \brief A templated vector/matrix object.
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

#include "../toolboxes/allocation_toolbox.hpp"
#include "../basic_types/datatype_structure.hpp"
#include "../parallelization/vectorization.hpp"

#include <utility>
#include <type_traits>

/// \addtogroup Containers
/// @{

/*!
 * \enum StorageType
 * \brief Supported ways to flatten a matrix into an array.
 * Contiguous rows or contiguous columns respectively.
 */
enum class StorageType { RowMajor = 0, COLUMN_MAJOR = 1 };

/*!
 * \enum SizeType
 * \brief Special value "DynamicSize" to indicate a dynamic size.
 */
enum SizeType : size_t { DYNAMIC_SIZE = 0 };

/*--- Namespace to "hide" helper classes and
 functions used by the container class. ---*/
namespace container_details {
/*!
 * \class AccessorImpl
 * \brief Base accessor class and version of template for both sizes known at compile time.
 *
 * The actual container inherits from this class, this is to reduce the number of
 * methods that need to be redefined with each size specialization.
 */
template <typename Index_t, class Scalar_t, StorageType Store, size_t AlignSize, size_t StaticRows, size_t StaticCols>
class AccessorImpl {
  static_assert(StaticRows != 1 || Store != StorageType::COLUMN_MAJOR, "Row vector should have row-major storage.");
  static_assert(StaticCols != 1 || Store != StorageType::RowMajor, "Column vector should have column-major storage.");

 protected:
  /*!
   * For static specializations AlignSize will force the alignment
   * specification of the entire class, not just the data.
   */
  alignas(AlignSize) Scalar_t m_data[StaticRows * StaticCols];

  /*!
   * Static size specializations use this do-nothing allocation macro.
   */
#define DUMMY_ALLOCATOR                                              \
  void m_allocate(size_t sz, Index_t rows, Index_t cols) noexcept {} \
  void m_destroy() noexcept {}

  /*!
   * Dynamic size specializations use this one, EXTRA is used to set some
   * runtime internal value that depend on the number of rows/columns.
   * What values need setting depends on the specialization as not all have
   * members for e.g. number of rows and cols (static size optimization).
   * Because aligned allocation is used, "placement new" is used after to
   * default construct the elements of non-trivial type. Such types also
   * need to be destructed explicitly before freeing the memory.
   */
#define REAL_ALLOCATOR(EXTRA)                                                                      \
  static_assert(MemoryAllocation::is_power_of_two(AlignSize), "AlignSize is not a power of two."); \
                                                                                                   \
  void m_allocate(size_t sz, Index_t rows, Index_t cols) noexcept {                                \
    EXTRA;                                                                                         \
    m_data = MemoryAllocation::AlignedAlloc<Scalar_t>(AlignSize, sz);                              \
    if (!std::is_trivial<Scalar_t>::value)                                                         \
      for (size_t i = 0; i < size(); ++i) new (m_data + i) Scalar_t();                             \
  }                                                                                                \
                                                                                                   \
  void m_destroy() noexcept {                                                                      \
    if (!std::is_trivial<Scalar_t>::value)                                                         \
      for (size_t i = 0; i < size(); ++i) m_data[i].~Scalar_t();                                   \
    MemoryAllocation::AlignedFree<Scalar_t>(m_data);                                               \
  }

  DUMMY_ALLOCATOR

 public:
  /*!
   * Dynamic types need to manage internal data as the derived class would
   * not compile if it tried to set m_data to null on static specializations.
   * Move construct/assign are enabled by transferring ownership of data
   * pointer, the rvalue is left in the empty state.
   * The default ctor needs to "INIT" some fields. The move ctor/assign need
   * to "MOVE" those fields, i.e. copy and set "other" appropriately.
   */
#define CUSTOM_CTOR_AND_DTOR_BASE(INIT, MOVE)              \
  AccessorImpl() noexcept : m_data(nullptr) { INIT; }      \
                                                           \
  AccessorImpl(AccessorImpl&& other) noexcept {            \
    MOVE;                                                  \
    m_data = other.m_data;                                 \
    other.m_data = nullptr;                                \
  }                                                        \
                                                           \
  AccessorImpl& operator=(AccessorImpl&& other) noexcept { \
    m_destroy();                                           \
    MOVE;                                                  \
    m_data = other.m_data;                                 \
    other.m_data = nullptr;                                \
    return *this;                                          \
  }                                                        \
                                                           \
  ~AccessorImpl() noexcept { m_destroy(); }

  /*!
   * Shorthand for when specialization has only one more member than m_data.
   */
#define CUSTOM_CTOR_AND_DTOR(X) CUSTOM_CTOR_AND_DTOR_BASE(X = 0, X = other.X; other.X = 0)

  /*!
   * Universal accessors return a raw pointer to the data.
   */
#define UNIV_ACCESSORS                                      \
  bool empty() const noexcept { return size() == 0; }       \
  Scalar_t* data() noexcept { return m_data; }              \
  const Scalar_t* data() const noexcept { return m_data; }  \
  Scalar_t* begin() noexcept { return data(); }             \
  const Scalar_t* begin() const noexcept { return data(); } \
  Scalar_t* end() noexcept { return data() + size(); }      \
  const Scalar_t* end() const noexcept { return data() + size(); }

  /*!
   * Operator (,) gives pointwise access, operator [] returns a pointer to the
   * first element of the row/column of a row/column-major matrix respectively.
   */
#define MATRIX_ACCESSORS(M, N)                                                  \
  UNIV_ACCESSORS                                                                \
  Index_t rows() const noexcept { return M; }                                   \
  Index_t cols() const noexcept { return N; }                                   \
  size_t size() const noexcept { return M * N; }                                \
                                                                                \
  const Scalar_t& operator()(const Index_t i, const Index_t j) const noexcept { \
    assert(i >= 0 && i < M && j >= 0 && j < N);                                 \
    if constexpr (Store == StorageType::RowMajor) {                             \
      return m_data[i * N + j];                                                 \
    } else {                                                                    \
      return m_data[i + j * M];                                                 \
    }                                                                           \
  }                                                                             \
                                                                                \
  Scalar_t& operator()(const Index_t i, const Index_t j) noexcept {             \
    const AccessorImpl& const_this = *this;                                     \
    return const_cast<Scalar_t&>(const_this(i, j));                             \
  }                                                                             \
                                                                                \
  const Scalar_t* operator[](const Index_t k) const noexcept {                  \
    if constexpr (Store == StorageType::RowMajor) {                             \
      assert(k >= 0 && k < M);                                                  \
      return &m_data[k * N];                                                    \
    } else {                                                                    \
      assert(k >= 0 && k < N);                                                  \
      return &m_data[k * M];                                                    \
    }                                                                           \
  }                                                                             \
                                                                                \
  Scalar_t* operator[](const Index_t k) noexcept {                              \
    const AccessorImpl& const_this = *this;                                     \
    return const_cast<Scalar_t*>(const_this[k]);                                \
  }

  /*!
   * Vectors provide both [] and () with the same behavior.
   */
#define VECTOR_ACCESSORS(M, ROWMAJOR)                          \
  UNIV_ACCESSORS                                               \
  Index_t rows() const noexcept { return ROWMAJOR ? 1 : M; }   \
  Index_t cols() const noexcept { return ROWMAJOR ? M : 1; }   \
  size_t size() const noexcept { return M; }                   \
                                                               \
  Scalar_t& operator()(const Index_t i) noexcept {             \
    assert(i >= 0 && i < M);                                   \
    return m_data[i];                                          \
  }                                                            \
                                                               \
  const Scalar_t& operator()(const Index_t i) const noexcept { \
    assert(i >= 0 && i < M);                                   \
    return m_data[i];                                          \
  }                                                            \
                                                               \
  Scalar_t& operator[](const Index_t i) noexcept {             \
    assert(i >= 0 && i < M);                                   \
    return m_data[i];                                          \
  }                                                            \
                                                               \
  const Scalar_t& operator[](const Index_t i) const noexcept { \
    assert(i >= 0 && i < M);                                   \
    return m_data[i];                                          \
  }

  MATRIX_ACCESSORS(StaticRows, StaticCols)
};

/*!
 * Specialization for compile-time number of columns.
 */
template <typename Index_t, class Scalar_t, StorageType Store, size_t AlignSize, size_t StaticCols>
class AccessorImpl<Index_t, Scalar_t, Store, AlignSize, DYNAMIC_SIZE, StaticCols> {
  static_assert(StaticCols != 1 || Store != StorageType::RowMajor, "Column vector should have column-major storage.");

 protected:
  Index_t mRows;
  Scalar_t* m_data;

  REAL_ALLOCATOR(mRows = rows)

 public:
  CUSTOM_CTOR_AND_DTOR(mRows)

  MATRIX_ACCESSORS(mRows, StaticCols)
};

/*!
 * Specialization for compile-time number of columns.
 */
template <typename Index_t, class Scalar_t, StorageType Store, size_t AlignSize, size_t StaticRows>
class AccessorImpl<Index_t, Scalar_t, Store, AlignSize, StaticRows, DYNAMIC_SIZE> {
  static_assert(StaticRows != 1 || Store != StorageType::COLUMN_MAJOR, "Row vector should have row-major storage.");

 protected:
  Index_t mCols;
  Scalar_t* m_data;

  REAL_ALLOCATOR(mCols = cols)

 public:
  CUSTOM_CTOR_AND_DTOR(mCols)

  MATRIX_ACCESSORS(StaticRows, mCols)
};

/*!
 * Specialization for fully dynamic sizes (generic matrix).
 */
template <typename Index_t, class Scalar_t, StorageType Store, size_t AlignSize>
class AccessorImpl<Index_t, Scalar_t, Store, AlignSize, DYNAMIC_SIZE, DYNAMIC_SIZE> {
 protected:
  Index_t mRows, mCols;
  Scalar_t* m_data;

  REAL_ALLOCATOR(mRows = rows; mCols = cols)

 public:
  CUSTOM_CTOR_AND_DTOR_BASE(mRows = 0; mCols = 0, mRows = other.mRows; other.mRows = 0; mCols = other.mCols;
                            other.mCols = 0)

  MATRIX_ACCESSORS(mRows, mCols)
};

/*!
 * Specialization for static column-vector.
 */
template <typename Index_t, class Scalar_t, size_t AlignSize, size_t StaticRows>
class AccessorImpl<Index_t, Scalar_t, StorageType::COLUMN_MAJOR, AlignSize, StaticRows, 1> {
 protected:
  alignas(AlignSize) Scalar_t m_data[StaticRows];

  DUMMY_ALLOCATOR

 public:
  VECTOR_ACCESSORS(StaticRows, false)
};

/*!
 * Specialization for dynamic column-vector.
 */
template <typename Index_t, class Scalar_t, size_t AlignSize>
class AccessorImpl<Index_t, Scalar_t, StorageType::COLUMN_MAJOR, AlignSize, DYNAMIC_SIZE, 1> {
 protected:
  Index_t mRows;
  Scalar_t* m_data;

  REAL_ALLOCATOR(mRows = rows)

 public:
  CUSTOM_CTOR_AND_DTOR(mRows)

  VECTOR_ACCESSORS(mRows, false)
};

/*!
 * Specialization for static row-vector.
 */
template <typename Index_t, class Scalar_t, size_t AlignSize, size_t StaticCols>
class AccessorImpl<Index_t, Scalar_t, StorageType::RowMajor, AlignSize, 1, StaticCols> {
 protected:
  alignas(AlignSize) Scalar_t m_data[StaticCols];

  DUMMY_ALLOCATOR

 public:
  VECTOR_ACCESSORS(StaticCols, true)
};

/*!
 * Specialization for dynamic row-vector.
 */
template <typename Index_t, class Scalar_t, size_t AlignSize>
class AccessorImpl<Index_t, Scalar_t, StorageType::RowMajor, AlignSize, 1, DYNAMIC_SIZE> {
 protected:
  Index_t mCols;
  Scalar_t* m_data;

  REAL_ALLOCATOR(mCols = cols)

 public:
  CUSTOM_CTOR_AND_DTOR(mCols)

  VECTOR_ACCESSORS(mCols, true)
};

#undef CUSTOM_CTOR_AND_DTOR_BASE
#undef CUSTOM_CTOR_AND_DTOR
#undef DUMMY_ALLOCATOR
#undef REAL_ALLOCATOR
#undef MATRIX_ACCESSORS
#undef VECTOR_ACCESSORS
#undef UNIV_ACCESSORS
}  // namespace container_details

/*!
 * \brief Tag to construct a static-size C2DContainer without initializing its data.
 */
struct C2DUninitialized {};

/*!
 * \class C2DContainer
 * \brief A templated matrix/vector-like object.
 *
 * See notes about MATRIX_ACCESSORS and VECTOR_ACCESSORS for how to access data.
 * For how to construct/resize/initialize see methods below.
 *
 * Template parameters:
 *
 * \param Index_t    - The data type (built-in) for indices, signed and unsigned allowed.
 * \param Scalar_t   - The stored data type, anything that can be default constructed.
 * \param Store      - Mode to map 1D to 2D, row-major or column-major.
 * \param AlignSize  - Desired alignment for the data in bytes, 0 means default.
 * \param StaticRows - Number of rows at compile time, for dynamic (sized at runtime) use "DynamicSize".
 * \param StaticCols - As above for columns.
 *
 * \note All accesses to data are range checked via assertions, for
 * release compile with -DNDEBUG to avoid the associated overhead.
 *
 */
template <typename Index_t, class Scalar_t, StorageType Store, size_t AlignSize, size_t StaticRows, size_t StaticCols>
class C2DContainer
    : public container_details::AccessorImpl<Index_t, Scalar_t, Store, AlignSize, StaticRows, StaticCols> {
  static_assert(std::is_integral<Index_t>::value);

 private:
  using Base = container_details::AccessorImpl<Index_t, Scalar_t, Store, AlignSize, StaticRows, StaticCols>;
  using Base::m_allocate;
  using Base::m_data;
  using Base::m_destroy;

 public:
  using Base::cols;
  using Base::rows;
  using Base::size;
  using Index = Index_t;
  using Scalar = Scalar_t;
  static constexpr StorageType STORAGE = Store;
  static constexpr bool IS_VECTOR = (StaticRows == 1) || (StaticCols == 1);
  static constexpr bool IS_ROW_MAJOR = (Store == StorageType::RowMajor);
  static constexpr bool IS_COLUMN_MAJOR = (Store == StorageType::COLUMN_MAJOR);
  static constexpr size_t STATIC_SIZE = StaticRows * StaticCols;
  static constexpr size_t STATIC_N_ROWS = StaticRows;
  static constexpr size_t STATIC_N_COLS = StaticCols;

  /*!
   * \brief Scalar iterator to the inner dimension of the container, read-only.
   */
  class CInnerIter {
   private:
    const Index mIncrement;
    const Scalar* mPtr;

   public:
    CInnerIter() = delete;

    FORCEINLINE CInnerIter(const Scalar* ptr, Index increment) noexcept : mIncrement(increment), mPtr(ptr) {}

    FORCEINLINE Scalar operator*() const noexcept { return *mPtr; }

    FORCEINLINE CInnerIter operator++(int) noexcept {
      auto ret = *this;
      mPtr += mIncrement;
      return ret;
    }
  };

  /*!
   * \brief SIMD iterator to the inner dimension of the container,
   * read-only, generic non-contiguous access.
   */
  template <class IndexSIMD_t>
  class CInnerIterGather {
   private:
    static_assert(std::is_integral<typename IndexSIMD_t::Scalar>::value);
    enum { SIZE = IndexSIMD_t::SIZE };
    IndexSIMD_t mOffsets;
    const Index mIncrement;
    const Scalar* const mData;

   public:
    CInnerIterGather() = delete;

    FORCEINLINE CInnerIterGather(const Scalar* data, Index increment, IndexSIMD_t offsets) noexcept
        : mOffsets(offsets), mIncrement(increment), mData(data) {}

    FORCEINLINE simd::Array<Scalar, SIZE> operator*() const noexcept {
      return simd::Array<Scalar, SIZE>(mData, mOffsets);
    }

    FORCEINLINE CInnerIterGather operator++(int) noexcept {
      auto ret = *this;
      mOffsets += mIncrement;
      return ret;
    }
  };

 private:
  /*!
   * \brief Logic to resize data according to arguments, a non DynamicSize cannot be changed.
   */
  size_t MResize(Index_t rows, Index_t cols) noexcept {
    /*--- fully static, no allocation needed ---*/
    if (STATIC_SIZE != DYNAMIC_SIZE) return STATIC_SIZE;

    /*--- dynamic row vector, swap size specification ---*/
    if (StaticRows == 1 && IS_VECTOR) {
      cols = rows;
      rows = 1;
    }

    /*--- assert a static size is not being asked to change ---*/
    if (StaticRows != DYNAMIC_SIZE) assert(rows == StaticRows && "A static size was asked to change.");
    if (StaticCols != DYNAMIC_SIZE) assert(cols == StaticCols && "A static size was asked to change.");

    /*--- "rectify" sizes before continuing as asserts are usually dissabled ---*/
    rows = (StaticRows != DYNAMIC_SIZE) ? StaticRows : rows;
    cols = (StaticCols != DYNAMIC_SIZE) ? StaticCols : cols;

    /*--- number of requested elements ---*/
    size_t reqSize = rows * cols;

    /*--- compare with current dimensions to determine if deallocation
     is needed, also makes the container safe against self assignment
     no need to check for 0 size as the allocators handle that ---*/
    if (rows == this->rows() && cols == this->cols()) return reqSize;

    m_destroy();

    /*--- request actual allocation to base class as it needs specialization ---*/
    size_t bytes = reqSize * sizeof(Scalar_t);
    m_allocate(bytes, rows, cols);

    return reqSize;
  }

 public:
  /*!
   * \brief Default ctor.
   */
  C2DContainer() noexcept : Base() {}

  /*!
   * \brief Static-size ctor that leaves the data uninitialized, unlike the default ctor which
   *        value-initializes (zeroes) it. For hot-path temporaries that write before they read.
   */
  explicit C2DContainer(C2DUninitialized) noexcept {
    static_assert(StaticRows != DYNAMIC_SIZE && StaticCols != DYNAMIC_SIZE, "Requires a static size.");
  }

  /*!
   * \brief Sizing ctor (no initialization of data).
   * For matrices size1 is rows and size2 columns, for vectors size1 is lenght and size2 is ignored.
   */
  C2DContainer(const Index_t size1, const Index_t size2 = 1) noexcept : Base() { MResize(size1, size2); }

  /*!
   * \brief Copy ctor.
   */
  C2DContainer(const C2DContainer& other) noexcept : Base() {
    size_t sz = MResize(other.rows(), other.cols());
    for (size_t i = 0; i < sz; ++i) m_data[i] = other.m_data[i];
  }

  /*!
   * \brief Copy assignment operator, no re-allocation if sizes do not change.
   */
  C2DContainer& operator=(const C2DContainer& other) noexcept {
    size_t sz = MResize(other.rows(), other.cols());
    for (size_t i = 0; i < sz; ++i) m_data[i] = other.m_data[i];
    return *this;
  }

  /*!
   * \brief Move ctor, implemented by base class (if fully static works as copy).
   */
  C2DContainer(C2DContainer&&) = default;

  /*!
   * \brief Move assign operator, implemented by base class (if fully static works as copy).
   */
  C2DContainer& operator=(C2DContainer&&) = default;

  /*!
   * \overload Set all entries to rhs value (syntax sugar, see "resize").
   */
  C2DContainer& operator=(const Scalar_t& value) noexcept {
    setConstant(value);
    return *this;
  }

  /*!
   * \brief Request a change of size.
   * \note Providing an interface that allowed resizing with value could cause
   * overloading ambiguities when Scalar_t = Index_t, so we do not. But it
   * is possible to assign a constant on top of resize: A.resize(m,n) = x;
   */
  C2DContainer& resize(const Index_t size1, const Index_t size2 = 1) noexcept {
    MResize(size1, size2);
    return *this;
  }

  /*!
   * \brief Set value of all entries to "value".
   */
  void setConstant(const Scalar_t& value) noexcept {
    // GCC 13 has a false-positive about overflow of memcpy due to size being uint64_t, and its memcpy just int64_t.
    SU2_IGNORE_WARNING("-Wstringop-overflow")
    for (size_t i = 0; i < size(); ++i) m_data[i] = value;
    SU2_RESTORE_WARNING
  }

  /*!
   * \brief Get a scalar iterator to the inner dimension of the container.
   */
  FORCEINLINE CInnerIter InnerIter(Index_t row) const noexcept {
    return CInnerIter(&m_data[IS_ROW_MAJOR ? row * cols() : row], IS_ROW_MAJOR ? 1 : rows());
  }

  /*!
   * \brief Get a SIMD gather iterator to the inner dimension of the container.
   */
  template <class T, size_t N>
  FORCEINLINE CInnerIterGather<simd::Array<T, N> > InnerIter(simd::Array<T, N> row) const noexcept {
    return CInnerIterGather<simd::Array<T, N> >(m_data, IS_ROW_MAJOR ? 1 : rows(), IS_ROW_MAJOR ? row * cols() : row);
  }

  /*!
   * \brief Return copy of data in a static size container.
   * \param[in] row - Row of the matrix.
   * \param[in] start - Starting column to copy the data (amount determined by container size).
   */
  template <class StaticContainer>
  FORCEINLINE StaticContainer get(Index_t row, Index_t start = 0) const noexcept {
    constexpr size_t size = StaticContainer::STATIC_SIZE;
    static_assert(size, "This method requires a static output type.");
    assert(size <= cols() - start);
    StaticContainer ret;
    SU2_OMP_SIMD
    for (size_t i = 0; i < size; ++i)
      ret.data()[i] = m_data[IS_ROW_MAJOR ? row * cols() + i + start : row + (i + start) * rows()];
    return ret;
  }

  /*!
   * \brief Return copy of data in a static size container, SIMD version.
   */
  template <class StaticContainer, class T, size_t N>
  FORCEINLINE StaticContainer get(simd::Array<T, N> row, Index_t start = 0) const noexcept {
    constexpr size_t size = StaticContainer::STATIC_SIZE;
    static_assert(size, "This method requires a static output type.");
    assert(size <= cols() - start);
    StaticContainer ret;
    for (size_t k = 0; k < N; ++k) {
      SU2_OMP_SIMD_IF_NOT_AD
      for (size_t i = 0; i < size; ++i)
        ret.data()[i][k] = m_data[IS_ROW_MAJOR ? row[k] * cols() + i + start : row[k] + (i + start) * rows()];
    }
    return ret;
  }
};

/*!
 * \brief Useful typedefs with default template parameters
 */
template <class T>
using su2vector = C2DContainer<unsigned long, T, StorageType::COLUMN_MAJOR, 64, DYNAMIC_SIZE, 1>;
template <class T>
using su2matrix = C2DContainer<unsigned long, T, StorageType::RowMajor, 64, DYNAMIC_SIZE, DYNAMIC_SIZE>;
template <class T>
using ColMajorMatrix = C2DContainer<unsigned long, T, StorageType::COLUMN_MAJOR, 64, DYNAMIC_SIZE, DYNAMIC_SIZE>;

using su2activevector = su2vector<su2double>;
using su2activematrix = su2matrix<su2double>;

using su2passivevector = su2vector<passivedouble>;
using su2passivematrix = su2matrix<passivedouble>;

/// @}
