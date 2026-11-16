/*!
 * \file util.hpp
 * \brief Generic auxiliary functions.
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

#include <type_traits>

#include "../../../Common/include/option_structure.hpp"
#include "../../../Common/include/parallelization/vectorization.hpp"
#include "../../../Common/include/containers/C2DContainer.hpp"
#include "../../../Common/include/linear_algebra/CSysVector.hpp"
#include "../../../Common/include/linear_algebra/CSysMatrix.hpp"

/*!
 * \enum UpdateType
 * \brief Ways to update vectors and system matrices.
 * COLORING is the typical i/j update, whereas for REDUCTION
 * the fluxes are stored and the matrix diagonal is not modified.
 */
enum class UpdateType { COLORING, REDUCTION };

#ifdef CODI_FORWARD_TYPE
using SparseMatrixType = CSysMatrix<su2double>;
#else
using SparseMatrixType = CSysMatrix<su2mixedfloat>;
#endif

/*!
 * \brief Alignment of the static containers backing a flux value type.
 * \note Yields the type's own alignment for a SIMD array, and the plain type's natural
 *       alignment for a scalar; C2DContainer's AlignSize also accepts 0 to mean its own
 *       default, but that reaches `alignas(0)` on the static specializations, which some
 *       compilers warn about even though it is a no-op, so a real value is passed instead.
 */
template <class Type>
struct CAlignTraits {
  enum : size_t { ALIGN = alignof(Type) };
};

template <class Scalar_t, size_t N>
struct CAlignTraits<simd::Array<Scalar_t, N>> {
  enum : size_t { ALIGN = simd::Array<Scalar_t, N>::ALIGN };
};

/*!
 * \brief Static vector and matrix types.
 * \note These should be used instead of C-style arrays.
 */
template <class Type, size_t Size>
using Vector = C2DContainer<unsigned long, Type, StorageType::COLUMN_MAJOR, CAlignTraits<Type>::ALIGN, Size, 1>;

template <class Type, size_t Rows, size_t Cols>
using Matrix = C2DContainer<unsigned long, Type, StorageType::RowMajor, CAlignTraits<Type>::ALIGN, Rows, Cols>;

/*!
 * \brief The flux value type and lane count that go with an index type.
 * \note There is exactly one floating type in play, su2double, active under AD; a plain
 *       integral index reads one of it, a lane-vector index reads a lane-vector of it. This
 *       is what lets every helper below deduce its value type from the index it is handed,
 *       instead of a caller naming it explicitly.
 */
template <class Int>
struct CValueTraits;

template <>
struct CValueTraits<unsigned long> {
  using Double = su2double;
  static constexpr size_t SIZE = 1;
};

template <size_t N>
struct CValueTraits<simd::Array<unsigned long, N>> {
  using Double = simd::Array<su2double, N>;
  static constexpr size_t SIZE = N;
};

/*!
 * \brief Index type and lane count that go with a flux value type, the converse of
 *        CValueTraits, used where the value type is already known (e.g. a class template
 *        parameter) and the index type is what needs deriving.
 */
template <class Double>
struct CLaneTraits;

template <>
struct CLaneTraits<su2double> {
  using Int = unsigned long;
  static constexpr bool IS_ARRAY = false;
  static constexpr size_t SIZE = 1;
};

template <class Scalar_t, size_t N>
struct CLaneTraits<simd::Array<Scalar_t, N>> {
  using Int = simd::Array<unsigned long, N>;
  static constexpr bool IS_ARRAY = true;
  static constexpr size_t SIZE = N;
};

/*!
 * \brief Constexpr version of max.
 */
inline constexpr size_t Max(size_t a, size_t b) { return a > b ? a : b; }

/*!
 * \brief Simple pair type for i/j variables.
 */
template <class T>
struct CPair {
  T i, j;
};

/*!
 * \brief Blocks a template parameter from participating in argument deduction.
 * \note Deduction never applies a user conversion, so a parameter typed plain Double would
 *       force a caller passing a bare su2double constant (kappa, a limiter ramp) to have
 *       already broadcast it. Wrapping the parameter type here defers Double entirely to
 *       the other, genuinely deduced arguments, and the broadcast then happens as an
 *       ordinary implicit conversion at the call.
 */
template <class T>
struct CIdentity {
  using type = T;
};
template <class T>
using CNonDeduced = typename CIdentity<T>::type;

/*!
 * \brief Equation count of a model whose value is only known at runtime.
 */
constexpr size_t DYNAMIC = size_t(-1);

/*!
 * \brief Backing size of the static arrays of a dynamic model.
 * \note The scalar numerics cap the equation count at this value and error above it, so a
 *       configuration that fits them fits these kernels.
 */
constexpr size_t MAX_SCALAR_VAR = MAX_TRANSPORTED_SPECIES;

/*!
 * \brief Residual of one edge, accumulated by the convective and the diffusive terms.
 * \note flux_i and flux_j are the contributions to the rows of i and j. They are opposite
 *       for a conservative term and independent for a non-conservative one. The Jacobians
 *       map onto the ii, ij, ji and jj blocks of the edge. A dynamic model sizes the storage
 *       with the maximum and iterates to nVar, which the scheme sets from the solver.
 */
template <class Double, size_t nVar_>
struct EdgeResidual {
  /*!< \brief The Matrix<Double,1,1> a static nVar==1 model would otherwise need degenerates
   *   to vector-only indexing in C2DContainer (its RowMajor, one-row specialization), so the
   *   backing is never smaller than 2; the unused padding row/column is simply never visited,
   *   every loop here and in the model bounds itself to nVar, not Size. */
  static constexpr size_t SIZE = Max(2, (nVar_ == DYNAMIC) ? MAX_SCALAR_VAR : nVar_);

  Vector<Double, SIZE> fluxI, fluxJ;
  Matrix<Double, SIZE, SIZE> jacIi, jacIj, jacJi, jacJj;
  const size_t nVar;

  /*!
   * \brief Zero the terms of the equations in use, so that both terms can accumulate into them.
   * \note The storage is constructed uninitialized, so that a dynamic model, whose backing is
   *       sized for the maximum, only pays for zeroing the leading nVar rows and columns.
   */
  FORCEINLINE explicit EdgeResidual(size_t nEqn)
      : fluxI(C2DUninitialized{}),
        fluxJ(C2DUninitialized{}),
        jacIi(C2DUninitialized{}),
        jacIj(C2DUninitialized{}),
        jacJi(C2DUninitialized{}),
        jacJj(C2DUninitialized{}),
        nVar(nEqn) {
    for (size_t iVar = 0; iVar < nVar; ++iVar) {
      fluxI(iVar) = 0.0;
      fluxJ(iVar) = 0.0;
      for (size_t jVar = 0; jVar < nVar; ++jVar) {
        jacIi(iVar, jVar) = 0.0;
        jacIj(iVar, jVar) = 0.0;
        jacJi(iVar, jVar) = 0.0;
        jacJj(iVar, jVar) = 0.0;
      }
    }
  }
};

/*!
 * \brief Dot product.
 */
template <size_t nDim, class ForwardIterator, class T>
FORCEINLINE auto Dot(ForwardIterator iterator, const T* ptr) -> typename std::decay<decltype(*ptr)>::type {
  typename std::decay<decltype(*ptr)>::type sum = 0.0;
  for (size_t iDim = 0; iDim < nDim; ++iDim) {
    sum += *(iterator++) * ptr[iDim];
  }
  return sum;
}

/*!
 * \overload Dot product.
 */
template <size_t nDim, class Double, class ForwardIterator>
FORCEINLINE Double Dot(ForwardIterator iterator, const Vector<Double, nDim>& vector) {
  return Dot<nDim>(iterator, vector.data());
}

/*!
 * \overload Dot product.
 */
template <size_t nDim, class Double>
FORCEINLINE Double Dot(const Vector<Double, nDim>& a, const Vector<Double, nDim>& b) {
  return Dot<nDim>(a.data(), b.data());
}

/*!
 * \brief Squared norm.
 */
template <size_t nDim, class ForwardIterator>
FORCEINLINE auto SquaredNorm(ForwardIterator iterator) -> typename std::decay<decltype(*iterator)>::type {
  typename std::decay<decltype(*iterator)>::type sum = 0.0;
  for (size_t iDim = 0; iDim < nDim; ++iDim) {
    sum += pow(*(iterator++), 2);
  }
  return sum;
}

/*!
 * \overload Squared norm.
 */
template <size_t nDim, class Double>
FORCEINLINE Double SquaredNorm(const Vector<Double, nDim>& vector) {
  return SquaredNorm<nDim>(vector.data());
}

/*!
 * \brief Tangential projection.
 */
template <size_t nDim, class Double>
FORCEINLINE Vector<Double, nDim> TangentProjection(const Matrix<Double, nDim, nDim>& tensor,
                                                   const Vector<Double, nDim>& unitVector) {
  Vector<Double, nDim> proj;
  for (size_t iDim = 0; iDim < nDim; ++iDim) proj(iDim) = Dot(tensor[iDim], unitVector);

  Double normalProj = Dot(proj, unitVector);

  for (size_t iDim = 0; iDim < nDim; ++iDim) proj(iDim) -= normalProj * unitVector(iDim);

  return proj;
}

/*!
 * \brief Vector norm.
 */
template <size_t nDim, class Double>
FORCEINLINE Double Norm(const Vector<Double, nDim>& vector) {
  return sqrt(SquaredNorm(vector));
}

/*!
 * \brief Sign of a scalar, the counterpart of the SIMD sign for kernels that process one edge at a time.
 */
FORCEINLINE su2double sign(const su2double& x) { return 1 - 2 * (x < 0); }

/*--- One lane of an index or of a gathered value, the whole thing when there are no lanes.
 * Used by the kernels to process the lanes of a value one by one, whether it is SIMD or scalar. ---*/
FORCEINLINE unsigned long Lane(unsigned long iPoint, size_t) { return iPoint; }
template <size_t N>
FORCEINLINE unsigned long Lane(const simd::Array<unsigned long, N>& iPoint, size_t k) {
  return iPoint[k];
}
FORCEINLINE su2double& Lane(su2double& x, size_t) { return x; }
FORCEINLINE const su2double& Lane(const su2double& x, size_t) { return x; }
template <class T, size_t N>
FORCEINLINE T& Lane(simd::Array<T, N>& x, size_t k) {
  return x[k];
}
template <class T, size_t N>
FORCEINLINE const T& Lane(const simd::Array<T, N>& x, size_t k) {
  return x[k];
}

#ifndef CODI_REVERSE_TYPE
/*!
 * \brief Gather a single variable, from column iVar (0 by default) of row iPoint of a
 *        2D container, or from index iPoint of a 1D container.
 */
template <class Int, class Container, class Double = typename CValueTraits<Int>::Double>
FORCEINLINE Double GatherVariables(Int iPoint, const Container& vars, size_t iVar = 0) {
  return vars.template get<Vector<Double, 1>>(iPoint, iVar)(0);
}

/*!
 * \brief Gather nVar contiguous variables starting at column iVar (0 by default) of row
 *        iPoint of a 2D container.
 */
template <size_t nVar, class Int, class Container, class Double = typename CValueTraits<Int>::Double>
FORCEINLINE Vector<Double, nVar> GatherVariables(Int iPoint, const Container& vars, size_t iVar = 0) {
  return vars.template get<Vector<Double, nVar>>(iPoint, iVar);
}

/*!
 * \brief Gather an nRows x nCols block of a 3D container, from outer index iPoint and
 *        starting at middle index iRow.
 */
template <size_t nRows, size_t nCols, class Int, class Container, class Double = typename CValueTraits<Int>::Double>
FORCEINLINE Matrix<Double, nRows, nCols> GatherVariables(Int iPoint, const Container& vars, size_t iRow = 0) {
  return vars.template get<Matrix<Double, nRows, nCols>>(iPoint, iRow);
}
#else

namespace {
/*--- Rank of a container, from the element accessors it offers: a 1D container is indexed by
 * point alone, a 3D one by (point, row, column). A 3D container also answers a two-argument
 * call, but with an offset sub-matrix view rather than a scalar, which is why the rank is
 * detected up front instead of trying the access forms in turn. ---*/
template <class Container, class = void>
struct Is1D : std::false_type {};
template <class Container>
struct Is1D<Container, std::void_t<decltype(std::declval<const Container&>()(0ul))>> : std::true_type {};

template <class Container, class = void>
struct Is3D : std::false_type {};
template <class Container>
struct Is3D<Container, std::void_t<decltype(std::declval<const Container&>()(0ul, 0ul, 0ul))>> : std::true_type {};

/*--- Register one source element as a preaccumulation input, passing it through for the copy.
 * The registration has to happen here, on the reference into the container's own storage: a
 * copy has a fresh identifier of its own, and registering that instead would sever the source
 * from the statement EndPreacc() stores. ---*/
FORCEINLINE const su2double& PreaccIn(const su2double& value) {
  AD::SetPreaccIn(value);
  return value;
}
}  // namespace

template <class Int, class Container, class Double = typename CValueTraits<Int>::Double>
FORCEINLINE Double GatherVariables(Int iPoint, const Container& vars, size_t iVar = 0) {
  Double x;
  for (size_t k = 0; k < CValueTraits<Int>::SIZE; ++k) {
    if constexpr (Is1D<Container>::value)
      Lane(x, k) = PreaccIn(vars(Lane(iPoint, k)));
    else
      Lane(x, k) = PreaccIn(vars(Lane(iPoint, k), iVar));
  }
  return x;
}

template <size_t nVar, class Int, class Container, class Double = typename CValueTraits<Int>::Double>
FORCEINLINE Vector<Double, nVar> GatherVariables(Int iPoint, const Container& vars, size_t iVar = 0) {
  Vector<Double, nVar> x;
  for (size_t i = 0; i < nVar; ++i) {
    for (size_t k = 0; k < CValueTraits<Int>::SIZE; ++k) {
      if constexpr (Is3D<Container>::value)
        Lane(x(i), k) = PreaccIn(vars(Lane(iPoint, k), iVar, i));
      else
        Lane(x(i), k) = PreaccIn(vars(Lane(iPoint, k), iVar + i));
    }
  }
  return x;
}

template <size_t nRows, size_t nCols, class Int, class Container, class Double = typename CValueTraits<Int>::Double>
FORCEINLINE Matrix<Double, nRows, nCols> GatherVariables(Int iPoint, const Container& vars, size_t iRow = 0) {
  Matrix<Double, nRows, nCols> x;
  for (size_t i = 0; i < nRows; ++i) {
    for (size_t j = 0; j < nCols; ++j) {
      for (size_t k = 0; k < CValueTraits<Int>::SIZE; ++k) {
        Lane(x(i, j), k) = PreaccIn(vars(Lane(iPoint, k), iRow + i, j));
      }
    }
  }
  return x;
}
#endif

/*!
 * \brief Register the leading nVar entries of a static vector as preaccumulation outputs.
 * \note A lane vector is registered one lane at a time, a scalar in one call; a kernel therefore
 *       reaches this rather than AD::SetPreaccOut directly, and reads the same whichever value
 *       type it is bound to.
 */
template <class Double, size_t Size>
FORCEINLINE void SetPreaccOut(Vector<Double, Size>& x, size_t nVar) {
  if constexpr (!CLaneTraits<Double>::IS_ARRAY) {
    AD::SetPreaccOut(x, static_cast<int>(nVar));
  } else {
    AD::SetPreaccOut(x, static_cast<int>(nVar), Double::SIZE);
  }
}

/*!
 * \brief Stop the AD preaccumulation.
 */
template <class Double, size_t nVar>
FORCEINLINE void StopPreacc(Vector<Double, nVar>& x) {
  SetPreaccOut(x, nVar);
  AD::EndPreacc();
}

/*!
 * \brief Distance vector, from point i to point j of one container.
 */
template <size_t nDim, class Int, class Container, class Double = typename CValueTraits<Int>::Double>
FORCEINLINE Vector<Double, nDim> DistanceVector(Int iPoint, Int jPoint, const Container& coords) {
  return DistanceVector<nDim>(iPoint, coords, jPoint, coords);
}

/*!
 * \brief Distance vector, from point i of one container to point j of another.
 * \note The two endpoints of a boundary flux read different containers, the solver's own
 *       and the marker's ghost one; the interior edge loop passes the same container twice.
 */
template <size_t nDim, class Int, class Container, class Double = typename CValueTraits<Int>::Double>
FORCEINLINE Vector<Double, nDim> DistanceVector(Int iPoint, const Container& coordsI, Int jPoint,
                                                const Container& coordsJ) {
  auto coordI = GatherVariables<nDim>(iPoint, coordsI);
  auto coordJ = GatherVariables<nDim>(jPoint, coordsJ);
  Vector<Double, nDim> vectorIj;
  for (size_t iDim = 0; iDim < nDim; ++iDim) {
    vectorIj(iDim) = coordJ(iDim) - coordI(iDim);
  }
  return vectorIj;
}

/*!
 * \brief Blended difference for U-MUSCL reconstruction.
 * \param[in] gradProj - Gradient projection at point i: dot(grad_i, vector_ij).
 * \param[in] delta - Centered difference: V_j - V_i.
 * \param[in] kappa - Blending parameter.
 * \return Blended difference for reconstruction from point i.
 */
template <class Double>
FORCEINLINE Double UmusclProjection(const Double& gradProj, const Double& delta, const CNonDeduced<Double>& kappa) {
  /*-------------------------------------------------------------------*/
  /*--- The MUSCL kappa-scheme reconstruction is typically written: ---*/
  /*---     V_L = V_i + 0.25 * dV_ij^kap, where                     ---*/
  /*---     dV_ij^kap = (1-kappa) dV_ij^upw + (1+kappa) dV_ij^cen,  ---*/
  /*---     dV_ij^cen = V_j - V_i,                                  ---*/
  /*---     dV_ij^upw = 2 grad(Vi) dot vector_ij - dV_ij^cen.       ---*/
  /*--- To maintain proper scaling for edge limiters, the result of ---*/
  /*--- this function is 0.5 * dV_ij^kap.                           ---*/
  /*-------------------------------------------------------------------*/
  return (1.0 - kappa) * gradProj + kappa * delta;
}

/*!
 * \brief Reads the gradient rows of one point as one block, gathered up front.
 * \note This is what a kernel whose variable count is a compile-time constant above one wants:
 *       one gather of the whole nVarGrad x nDim block instead of nVarGrad of them.
 */
template <size_t nVarGrad, size_t nDim, class Double, class Gradient_t>
struct CGradientBlock {
  using Int = typename CLaneTraits<Double>::Int;
  Matrix<Double, nVarGrad, nDim> rows;

  FORCEINLINE CGradientBlock(Int iPoint, const Gradient_t& gradient, size_t iRow)
      : rows(GatherVariables<nVarGrad, nDim>(iPoint, gradient, iRow)) {}

  FORCEINLINE Double Project(size_t iVar, const Vector<Double, nDim>& vectorIj) const {
    return Dot<nDim>(rows[iVar], vectorIj);
  }
};

/*!
 * \brief Reads the gradient rows of one point one row at a time.
 * \note This is what a runtime variable count forces, since the block shape would not be a
 *       compile-time constant, and what a single variable forces, since its block would be a
 *       Matrix<Double,1,nDim>: that shape satisfies IsVector and would silently degenerate into
 *       a lone scalar instead of failing to compile.
 */
template <size_t nDim, class Double, class Gradient_t>
struct CGradientRows {
  using Int = typename CLaneTraits<Double>::Int;
  const Int iPoint;
  const Gradient_t& gradient;
  const size_t iRow;

  FORCEINLINE Double Project(size_t iVar, const Vector<Double, nDim>& vectorIj) const {
    return Dot(GatherVariables<nDim>(iPoint, gradient, iRow + iVar), vectorIj);
  }
};

/*!
 * \brief Gradient reader of one point, blocked or row by row according to nVarGrad_.
 */
template <size_t nVarGrad_, size_t nDim, class Double, class Gradient_t>
FORCEINLINE auto GradientReader(typename CLaneTraits<Double>::Int iPoint, const Gradient_t& gradient, size_t iRow) {
  if constexpr (nVarGrad_ > 1) {
    return CGradientBlock<nVarGrad_, nDim, Double, Gradient_t>(iPoint, gradient, iRow);
  } else {
    return CGradientRows<nDim, Double, Gradient_t>{iPoint, gradient, iRow};
  }
}

/*!
 * \brief How the reconstructed differences are limited.
 */
enum class MusclLimiter { NONE, EDGE, POINT };

/*!
 * \brief U-MUSCL reconstruction of nVarGrad variables, from the gradient rows starting at iRow.
 * \note The limiter kind is a template parameter so that the choice is made once, outside the
 *       loop, by the dispatching overload below.
 * \param[in] iRow - Starting row of gradient (and column of limiter) to read, for reconstructing
 *            a slice of a larger set of gradients (e.g. only the velocity out of the primitives).
 * \param[in] nVarGradRuntime - Variable count of a Dynamic model, known only at runtime; ignored
 *            (falling back to nVarGrad_ or VarType::nVar) when left at its default of 0.
 */
template <MusclLimiter limiterKind, size_t nVarGrad_ = 0, size_t nDim, class Double, class VarType, class Limiter_t,
          class Gradient_t>
FORCEINLINE void Muscl(typename CLaneTraits<Double>::Int iPoint, typename CLaneTraits<Double>::Int jPoint,
                       const Vector<Double, nDim>& vectorIj, const Gradient_t& gradient, const Limiter_t& limiter,
                       size_t iRow, CPair<VarType>& v, const CNonDeduced<Double>& kappa,
                       const CNonDeduced<Double>& umusclRamp, size_t nVarGradRuntime) {
  const size_t nVarGrad = nVarGrad_ > 0 ? nVarGrad_ : (nVarGradRuntime > 0 ? nVarGradRuntime : VarType::N_VAR);

  const auto gradI = GradientReader<nVarGrad_, nDim, Double>(iPoint, gradient, iRow);
  const auto gradJ = GradientReader<nVarGrad_, nDim, Double>(jPoint, gradient, iRow);

  for (size_t iVar = 0; iVar < nVarGrad; ++iVar) {
    /*--- Centered difference, needed for the U-MUSCL projection and the edge limiter. ---*/
    const Double deltaIj = v.j.all(iVar) - v.i.all(iVar);

    /*--- U-MUSCL reconstructed differences, to be halved when applied. ---*/
    const Double projI = umusclRamp * UmusclProjection(gradI.Project(iVar, vectorIj), deltaIj, kappa);
    const Double projJ = umusclRamp * UmusclProjection(gradJ.Project(iVar, vectorIj), deltaIj, kappa);

    Double limI = 1.0, limJ = 1.0;
    if constexpr (limiterKind == MusclLimiter::EDGE) {
      const Double deltaIj2 = pow(deltaIj, 2) + 1e-6;
      limI = (deltaIj2 + projI * deltaIj) / (pow(projI, 2) + deltaIj2);
      limJ = (deltaIj2 + projJ * deltaIj) / (pow(projJ, 2) + deltaIj2);
    } else if constexpr (limiterKind == MusclLimiter::POINT) {
      limI = GatherVariables(iPoint, limiter, iRow + iVar);
      limJ = GatherVariables(jPoint, limiter, iRow + iVar);
    }

    /*--- Apply reconstruction: V_L = V_i + 0.5 * lim * dV_ij^kap ---*/
    v.i.all(iVar) += 0.5 * limI * projI;
    v.j.all(iVar) -= 0.5 * limJ * projJ;
  }
}

/*!
 * \brief Reconstruct a slice of nVarGrad variables starting at column iRow, dispatching on the
 *        limiter type; shared by the flow and the scalar reconstructions so both call one body.
 */
template <size_t nVarGrad_ = 0, size_t nDim, class Double, class VarType, class Limiter_t, class Gradient_t>
FORCEINLINE void Reconstruct(typename CLaneTraits<Double>::Int iPoint, typename CLaneTraits<Double>::Int jPoint,
                             const Vector<Double, nDim>& vectorIj, const Gradient_t& gradient, const Limiter_t& limiter,
                             LIMITER limiterType, size_t iRow, CPair<VarType>& v, const CNonDeduced<Double>& kappa,
                             const CNonDeduced<Double>& umusclRamp, size_t nVarGradRuntime = 0) {
  switch (limiterType) {
    case LIMITER::NONE:
      Muscl<MusclLimiter::NONE, nVarGrad_>(iPoint, jPoint, vectorIj, gradient, limiter, iRow, v, kappa, umusclRamp,
                                           nVarGradRuntime);
      break;
    case LIMITER::VAN_ALBADA_EDGE:
      Muscl<MusclLimiter::EDGE, nVarGrad_>(iPoint, jPoint, vectorIj, gradient, limiter, iRow, v, kappa, umusclRamp,
                                           nVarGradRuntime);
      break;
    default:
      Muscl<MusclLimiter::POINT, nVarGrad_>(iPoint, jPoint, vectorIj, gradient, limiter, iRow, v, kappa, umusclRamp,
                                            nVarGradRuntime);
      break;
  }
}

/*!
 * \brief Update the matrix and right-hand-side of a linear system with one conservative flux.
 */
template <size_t nVar, class Double, class Int = typename CLaneTraits<Double>::Int>
FORCEINLINE void UpdateLinearSystem(Int iEdge, Int iPoint, Int jPoint, bool implicit, UpdateType updateType,
                                    Double updateMask, const Vector<Double, nVar>& flux,
                                    const Matrix<Double, nVar, nVar>& jacI, const Matrix<Double, nVar, nVar>& jacJ,
                                    CSysVector<su2double>& vector, SparseMatrixType& matrix) {
  if (updateType == UpdateType::COLORING) {
    vector.UpdateBlocks(iPoint, jPoint, flux, updateMask);
    if (implicit) {
      auto wasActive = AD::BeginPassive();
      if constexpr (CLaneTraits<Double>::IS_ARRAY) {
        matrix.SetBlocks(iEdge, iPoint, jPoint, jacI, jacJ, updateMask);
      } else {
        /*--- Same update as the SIMD SetBlocks, the off-diagonal blocks are overwritten. ---*/
        matrix.template UpdateBlocks<true>(iEdge, iPoint, jPoint, jacI, jacJ, updateMask);
      }
      AD::EndPassive(wasActive);
    }
  } else {
    vector.SetBlock(iEdge, flux, updateMask);
    if (implicit) {
      auto wasActive = AD::BeginPassive();
      matrix.SetBlocks(iEdge, jacI, jacJ, updateMask);
      AD::EndPassive(wasActive);
    }
  }
}

/*!
 * \brief Update the matrix and right-hand-side of a linear system with two independent row
 *        contributions and four independent Jacobian blocks.
 * \note It carries a second CSysVector, the target of flux_j under UpdateType::REDUCTION and
 *       unused under COLORING, where both rows are written directly.
 * \note The residual is the same under both update types, the Jacobian is not: REDUCTION writes
 *       the off-diagonal blocks only and CSysMatrix::SetDiagonalAsColumnSum then derives each
 *       diagonal block as minus the sum of its column, which equals the jac_ii and jac_jj computed
 *       here only where the flux is conservative (jac_ii == -jac_ji). A model whose diffusion
 *       coefficients differ between the two orientations of an edge, i.e. one that evaluates a
 *       non-conservative term at the point whose row it is writing, therefore converges along a
 *       slightly different path under the reducer, to the same solution.
 */
template <size_t nVar, class Double, class Int = typename CLaneTraits<Double>::Int>
FORCEINLINE void UpdateLinearSystem(Int iEdge, Int iPoint, Int jPoint, bool implicit, UpdateType updateType,
                                    Double updateMask, const EdgeResidual<Double, nVar>& res,
                                    CSysVector<su2double>& vector, CSysVector<su2double>& vectorDiff,
                                    SparseMatrixType& matrix) {
  if (updateType == UpdateType::COLORING) {
    vector.AddBlock(iPoint, res.fluxI, updateMask);
    vector.AddBlock(jPoint, res.fluxJ, updateMask);
    if (implicit) {
      auto wasActive = AD::BeginPassive();
      matrix.SetBlocks(iEdge, iPoint, jPoint, res.jacIi, res.jacIj, res.jacJi, res.jacJj, updateMask);
      AD::EndPassive(wasActive);
    }
  } else {
    vector.SetBlock(iEdge, res.fluxI, updateMask);
    vectorDiff.SetBlock(iEdge, res.fluxJ, updateMask);
    if (implicit) {
      auto wasActive = AD::BeginPassive();
      matrix.SetOffDiagBlocks(iEdge, res.jacIj, res.jacJi, updateMask);
      AD::EndPassive(wasActive);
    }
  }
}

/*!
 * \brief Store the (scalar) mass flux of an edge, e.g. for "bounded scalar" transport equations.
 * \note No-op if "target" is null. As with CEdge's Nodes/Normal, edges within a SIMD group are
 * contiguous (coloring groups are multiples of the SIMD size), so this is a plain vectorized store
 * starting at iEdge[0], relying on "target" being padded to a multiple of the SIMD size.
 */
template <class Double, class Int = typename CLaneTraits<Double>::Int>
FORCEINLINE void UpdateEdgeMassFlux(Int iEdge, const Double& massFlux, su2activevector* target) {
  if (!target) return;
  if constexpr (CLaneTraits<Double>::IS_ARRAY) {
    massFlux.store(&(*target)[iEdge[0]]);
  } else {
    (*target)[iEdge] = massFlux;
  }
}
