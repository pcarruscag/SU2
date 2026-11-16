/*!
 * \file CNumericsSIMDKernel.hpp
 * \brief Implementation of the SIMD numerics interface with a flux kernel.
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

#pragma once

#include "CNumericsSIMD.hpp"
#include "flow/variables.hpp"
#include "../variables/CEulerVariable.hpp"
#include "../../../Common/include/geometry/CGeometry.hpp"

/*!
 * \brief The sides (see variables.hpp) of interior edges, both points are the solver's.
 * \note The containers are fetched from the variables and the geometry at each use, so that the
 * kernels see the same data flow as when they read the solver's variables and geometry directly.
 */
template <class VariableType>
struct CFlowInteriorSides {
  using VariableI = VariableType;
  using VariableJ = VariableType;

  const VariableType& nodes;
  const CGeometry& geometry;

  /*--- The points of an edge, computed by the kernels from their copy of the edge index (computing them
   * outside of the kernels, e.g. to pass them as arguments, results in significantly worse code). ---*/
  template <class Int>
  FORCEINLINE Int PointI(const Int& iEdge) const {
    return geometry.edges->GetNode(iEdge, 0);
  }
  template <class Int>
  FORCEINLINE Int PointJ(const Int& iEdge) const {
    return geometry.edges->GetNode(iEdge, 1);
  }
  FORCEINLINE const VariableType& NodesI() const { return nodes; }
  FORCEINLINE const VariableType& NodesJ() const { return nodes; }
  FORCEINLINE const su2activematrix& CoordI() const { return geometry.nodes->GetCoord(); }
  FORCEINLINE const su2activematrix& CoordJ() const { return geometry.nodes->GetCoord(); }
  FORCEINLINE const su2activematrix& GridVelI() const { return geometry.nodes->GetGridVel(); }
  FORCEINLINE const su2activematrix& GridVelJ() const { return geometry.nodes->GetGridVel(); }
  FORCEINLINE const su2activematrix& Normals() const { return geometry.edges->GetNormal(); }
  FORCEINLINE const CGeometry& Geometry() const { return geometry; }
};

/*!
 * \class CNumericsSIMDKernel
 * \ingroup ConvDiscr
 * \brief Implements the interface with a flux kernel, whose type of values (Kernel::Double) is either
 * the SIMD type of the interface, or a scalar, in which case the edges of a group are computed one by one.
 * \note The scalar version is for schemes that are not (yet) vectorized, which can then share the edge loop.
 */
template <class Kernel>
class CNumericsSIMDKernel final : public CNumericsSIMD, private Kernel {
 public:
  /*!
   * \brief Constructor, forward everything to the kernel.
   */
  template <class... Ts>
  CNumericsSIMDKernel(Ts&... args) : Kernel(args...) {}

  void ComputeFlux(Int iEdge, const CConfig& config, const CGeometry& geometry, const CVariable& solution,
                   UpdateType updateType, Double updateMask, CSysVector<su2double>& vector, SparseMatrixType& matrix,
                   su2activevector* edgeMassFluxes) const override {
    const CFlowInteriorSides<CEulerVariable> sides{static_cast<const CEulerVariable&>(solution), geometry};
    const auto opt = Kernel::InteriorOptions(config);

    if constexpr (std::is_same_v<typename Kernel::Double, Double>) {
      Kernel::ComputeFlux(opt, iEdge, sides, updateType, updateMask, vector, matrix, edgeMassFluxes);
    } else {
      static_assert(std::is_same_v<typename Kernel::Double, su2double>, "Kernels are either SIMD or scalar.");
      for (size_t k = 0; k < Double::SIZE; ++k) {
        if (updateMask[k] == 0) continue;
        Kernel::ComputeFlux(opt, iEdge[k], sides, updateType, updateMask[k], vector, matrix, edgeMassFluxes);
      }
    }
  }
};
