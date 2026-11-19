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

#include "CNumericsSIMD.hpp"
#include "flow/sides.hpp"

/*!
 * \brief Type of the flow variables of a kernel, CEulerVariable unless the kernel defines FlowVariable.
 */
template <class Kernel, class = void>
struct CKernelFlowVariable {
  using type = CEulerVariable;
};
template <class Kernel>
struct CKernelFlowVariable<Kernel, std::void_t<typename Kernel::FlowVariable>> {
  using type = typename Kernel::FlowVariable;
};

/*!
 * \brief Interface of the boundary fluxes of each type of flow variables.
 */
template <class FlowVariable>
struct CBoundaryNumericsOf {
  using type = CFlowBoundaryNumerics;
};
template <>
struct CBoundaryNumericsOf<CIncEulerVariable> {
  using type = CIncFlowBoundaryNumerics;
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
    using FlowVariable = typename CKernelFlowVariable<Kernel>::type;
    const CFlowInteriorSides<FlowVariable> sides{static_cast<const FlowVariable&>(solution), geometry};
    const auto opt = Kernel::InteriorOptions(config);

    /*--- Both rows of an edge are updated, and the mass flux stored for bounded-scalar transport. ---*/
    auto assembly = [&](const auto& iFace, const auto& mask) {
      return [&, iFace, mask](const auto& iPoint, const auto& jPoint, const auto& flux, const auto& jacI,
                              const auto& jacJ) {
        UpdateLinearSystem(iFace, iPoint, jPoint, opt.implicit, updateType, mask, flux, jacI, jacJ, vector, matrix);
        UpdateEdgeMassFlux(iFace, flux(0), edgeMassFluxes);
      };
    };

    if constexpr (std::is_same_v<typename Kernel::Double, Double>) {
      Kernel::ComputeFlux(opt, iEdge, sides, assembly(iEdge, updateMask));
    } else {
      static_assert(std::is_same_v<typename Kernel::Double, su2double>, "Kernels are either SIMD or scalar.");
      for (size_t k = 0; k < Double::SIZE; ++k) {
        if (updateMask[k] == 0) continue;
        Kernel::ComputeFlux(opt, iEdge[k], sides, assembly(iEdge[k], updateMask[k]));
      }
    }
  }
};

/*!
 * \class CFlowBoundaryKernel
 * \ingroup ConvDiscr
 * \brief Implements the boundary interface with a scalar flux kernel, the ghost point has no row, so only
 * the contribution to the interior point (residual and diagonal Jacobian block) is assembled.
 */
template <class Kernel>
class CFlowBoundaryKernel final : public CBoundaryNumericsOf<typename CKernelFlowVariable<Kernel>::type>::type,
                                  private Kernel {
  static_assert(std::is_same_v<typename Kernel::Double, su2double>, "Boundary kernels are scalar.");
  using Sides = CFlowBoundarySidesT<typename CKernelFlowVariable<Kernel>::type>;

 public:
  /*!
   * \brief Constructor, forward everything to the kernel.
   */
  template <class... Ts>
  CFlowBoundaryKernel(Ts&... args) : Kernel(args...) {}

  void ComputeResidual(unsigned long iVertex, const Sides& sides, const CFlowFluxOptions& opt,
                       CSysVector<su2double>& vector, SparseMatrixType& matrix) const override {
    Kernel::ComputeFlux(opt, iVertex, sides,
                        [&](unsigned long iPoint, unsigned long, const auto& flux, const auto& jacI, const auto&) {
                          for (size_t iVar = 0; iVar < flux.size(); ++iVar) vector(iPoint, iVar) += flux(iVar);
                          if (opt.implicit) {
                            auto wasActive = AD::BeginPassive();
                            matrix.AddBlock2Diag(iPoint, jacI);
                            AD::EndPassive(wasActive);
                          }
                        });
  }

  void ComputeFlux(unsigned long iVertex, const Sides& sides, const CFlowFluxOptions& opt, su2double* fluxOut,
                   su2double* jacobianOut) const override {
    Kernel::ComputeFlux(opt, iVertex, sides,
                        [&](unsigned long, unsigned long, const auto& flux, const auto& jacI, const auto&) {
                          const auto nVar = flux.size();
                          for (size_t iVar = 0; iVar < nVar; ++iVar) fluxOut[iVar] = flux(iVar);
                          if (!opt.implicit) return;
                          for (size_t iVar = 0; iVar < nVar; ++iVar)
                            for (size_t jVar = 0; jVar < nVar; ++jVar)
                              jacobianOut[iVar * nVar + jVar] = jacI(iVar, jVar);
                        });
  }
};
