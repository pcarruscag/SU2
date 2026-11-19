/*!
 * \file CNumericsSIMD.hpp
 * \brief Vectorized (SIMD) numerics classes.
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

#include "../../../Common/include/parallelization/vectorization.hpp"
#include "../numerics/util.hpp"

/*!
 * \brief Define Double and Int SIMD types.
 */
using Double = simd::Array<su2double>;
using Int = simd::Array<unsigned long, Double::SIZE>;

/*--- Forward declare a few classes used in name only by the interface. ---*/
class CConfig;
class CGeometry;
class CVariable;
class CFluidModel;
/*--- Defined in flow/sides.hpp. ---*/
struct CIncFluxData;

/*!
 * \class CNumericsSIMD
 * \ingroup ConvDiscr
 * \brief Base class to define the interface.
 * \note Implemented by CNumericsSIMDKernel (CNumericsSIMDKernel.hpp), see also CNoViscousFlux.
 */
class CNumericsSIMD {
 public:
  /*!
   * \brief Interface for edge flux computation.
   * \param[in] iEdge - The edges for flux computation.
   * \param[in] config - Problem definitions.
   * \param[in] geometry - Problem geometry.
   * \param[in] solution - Solution variables.
   * \param[in] updateType - Type of update done on vector and matrix.
   * \param[in] updateMask - SIMD array of 1's and 0's, the latter prevent the update.
   * \param[in,out] vector - Target for the fluxes.
   * \param[in,out] matrix - Target for the flux Jacobians.
   * \param[out] edgeMassFluxes - Optional, per-edge mass flux (density-equation flux),
   *             used by "bounded scalar" discretization of transported scalars (turbulence, species).
   * \note The update mask is used to handle "remainder" edges (nEdge mod simdSize).
   */
  virtual void ComputeFlux(Int iEdge, const CConfig& config, const CGeometry& geometry, const CVariable& solution,
                           UpdateType updateType, Double updateMask, CSysVector<su2double>& vector,
                           SparseMatrixType& matrix, su2activevector* edgeMassFluxes) const = 0;

  /*! \brief Destructor of the class. */
  virtual ~CNumericsSIMD(void) = default;

  /*!
   * \brief Factory method.
   * \param[in] config - Problem definitions.
   * \param[in] nDim - 2D or 3D.
   * \param[in] iMesh - Grid index.
   * \param[in] turbVars - Turbulence variables.
   * \param[in] fluidModels - Fluid models of the solver, one per thread (only used for real gases).
   */
  static CNumericsSIMD* CreateNumerics(const CConfig& config, int nDim, int iMesh, const CVariable* turbVars = nullptr,
                                       CFluidModel* const* fluidModels = nullptr);

  /*!
   * \brief Factory method of the incompressible flow kernels (defined in CNumericsSIMDInc.cpp).
   * \param[in] config - Problem definitions.
   * \param[in] nDim - 2D or 3D.
   * \param[in] iMesh - Grid index.
   * \param[in] data - Data of other solvers used by the kernels.
   * \return nullptr if the scheme has no kernel.
   */
  static CNumericsSIMD* CreateIncNumerics(const CConfig& config, int nDim, int iMesh, const CIncFluxData& data);
};

/*--- Defined in flow/sides.hpp. ---*/
class CEulerVariable;
class CIncEulerVariable;
template <class VariableType>
struct CFlowBoundarySidesT;
using CFlowBoundarySides = CFlowBoundarySidesT<CEulerVariable>;
using CIncFlowBoundarySides = CFlowBoundarySidesT<CIncEulerVariable>;
struct CFlowFluxOptions;

/*!
 * \class CFlowBoundaryNumericsBase
 * \ingroup ConvDiscr
 * \brief Interface for the flux of a boundary vertex between its interior point and its ghost point.
 * \note Implemented by CFlowBoundaryKernel (CNumericsSIMDKernel.hpp).
 * \tparam Sides - The sides of the boundary vertices (CFlowBoundarySidesT of the flow variables).
 */
template <class Sides>
class CFlowBoundaryNumericsBase {
 public:
  using SidesType = Sides;

  /*!
   * \brief Compute the flux of a vertex and add it, and its Jacobian w.r.t. the interior point, to the linear system.
   * \param[in] iVertex - Vertex of the marker of the sides.
   * \param[in] sides - Interior points and ghosts of the marker.
   * \param[in] opt - Options of the flux (implicit, viscous, etc.).
   * \param[in,out] vector - Target for the flux, at the row of the interior point.
   * \param[in,out] matrix - Target for the flux Jacobian, at the diagonal block of the interior point.
   */
  virtual void ComputeResidual(unsigned long iVertex, const Sides& sides, const CFlowFluxOptions& opt,
                               CSysVector<su2double>& vector, SparseMatrixType& matrix) const = 0;

  /*!
   * \brief Compute the flux of a vertex and its Jacobian w.r.t. the interior point, for boundaries that assemble them.
   * \param[out] flux - nVar values.
   * \param[out] jacobian - nVar x nVar values, row-major (only written if opt.implicit).
   */
  virtual void ComputeFlux(unsigned long iVertex, const Sides& sides, const CFlowFluxOptions& opt, su2double* flux,
                           su2double* jacobian) const = 0;

  /*! \brief Destructor of the class. */
  virtual ~CFlowBoundaryNumericsBase(void) = default;
};

/*!
 * \class CFlowBoundaryNumerics
 * \ingroup ConvDiscr
 * \brief Boundary fluxes of compressible flow.
 */
class CFlowBoundaryNumerics : public CFlowBoundaryNumericsBase<CFlowBoundarySides> {
 public:
  /*!
   * \brief Factory method, the convective scheme of the interior (without low dissipation), the Roe scheme for
   * centered schemes, and the viscous flux if the problem is viscous (the options can turn it off).
   * \return nullptr if the scheme has no kernel (the boundaries then use CNumerics).
   */
  static CFlowBoundaryNumerics* CreateNumerics(const CConfig& config, int nDim, int iMesh,
                                               const CVariable* turbVars = nullptr,
                                               CFluidModel* const* fluidModels = nullptr);
};

/*!
 * \class CIncFlowBoundaryNumerics
 * \ingroup ConvDiscr
 * \brief Boundary fluxes of incompressible flow (defined in CNumericsSIMDInc.cpp).
 */
class CIncFlowBoundaryNumerics : public CFlowBoundaryNumericsBase<CIncFlowBoundarySides> {
 public:
  /*!
   * \brief Factory method, the FDS scheme for all interior schemes (as the CNumerics of the boundaries), and the
   * viscous flux if the problem is viscous (the options can turn it off).
   * \return nullptr if the solver has no boundary kernel (pressure-based).
   */
  static CIncFlowBoundaryNumerics* CreateNumerics(const CConfig& config, int nDim, int iMesh, const CIncFluxData& data);
};
