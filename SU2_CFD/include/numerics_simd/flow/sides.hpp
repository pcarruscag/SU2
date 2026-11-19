/*!
 * \file sides.hpp
 * \brief Options of the flow flux kernels and access to the data of the two sides of a face.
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
#include "../../variables/CNSVariable.hpp"
#include "../../variables/CIncNSVariable.hpp"
#include "../../../../Common/include/geometry/CGeometry.hpp"

/*!
 * \brief Loop invariant options of a flow flux, the interior values come from the configuration
 * (see the InteriorOptions of the kernels), the boundaries turn reconstruction, low dissipation,
 * and the gradient correction off, and the viscous flux off where it is not imposed.
 * \note The interior options are built for each call of the kernels, so the compiler sees the
 * constant values (e.g. viscous) and the branches they guard cost nothing in the edge loop.
 */
struct CFlowFluxOptions {
  bool implicit = false;       /*!< \brief Whether the Jacobians are computed. */
  bool muscl = false;          /*!< \brief Whether the primitives are reconstructed (requires identical sides). */
  su2double umusclRamp = 1.0;  /*!< \brief MUSCL ramp times Newton-Krylov relaxation. */
  bool lowDissipation = true;  /*!< \brief Whether the low dissipation of the configuration applies. */
  bool convective = true;      /*!< \brief Whether the convective flux contributes (upwind schemes). */
  bool viscous = true;         /*!< \brief Whether the viscous decorator contributes. */
  bool correctGradient = true; /*!< \brief Whether the viscous decorator corrects the average gradient (finest grid). */
};

/*!
 * \brief Data of other solvers used by the incompressible flow kernels (null if not used).
 */
struct CIncFluxData {
  const CVariable* turbVars = nullptr;                    /*!< \brief Turbulence (UQ, Stochastic Backscatter Model). */
  const CVariable* speciesVars = nullptr;                 /*!< \brief Species (multicomponent fluids). */
  CFluidModel* const* fluidModels = nullptr;              /*!< \brief One per thread (multicomponent fluids). */
  const su2activematrix* enthalpyDiffusion = nullptr;     /*!< \brief Per point and species (multicomponent). */
  const su2activematrix* gradEnthalpyDiffusion = nullptr; /*!< \brief Its derivative w.r.t. the energy variable. */
  const su2activevector* massFluxes = nullptr;            /*!< \brief Per face (pressure-based method). */
};

/*--- The data of the two points of a face (edge or boundary vertex) is accessed through a "Sides" type:
 * PointI(iFace), PointJ(iFace) - The index of each side in its containers;
 * NodesI(), NodesJ() - The flow variables (primitives, gradients, sensors, etc.) of each side;
 * CoordI(), CoordJ(), GridVelI(), GridVelJ() - Containers of coordinates and grid velocities;
 * Normals() - The normals of the faces, indexed by iFace;
 * ContainerJ(c) - A container of the solver (e.g. turbulence variables) indexed as side j;
 * Geometry() - Only for interior edges (neighbor counts of the centered schemes).
 * The variables of the j side are accessed through NSNodes for the members of CNSVariable. ---*/

/*!
 * \brief The sides of interior edges, both points are the solver's.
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
  template <class Container>
  FORCEINLINE const Container& ContainerJ(const Container& container) const {
    return container;
  }
  FORCEINLINE const CGeometry& Geometry() const { return geometry; }
};

/*!
 * \brief A container of the solver read at the points of the vertices of a marker, i.e. indexed by vertex.
 * \note Offers the element access (operator()) and the gather (get) of the containers, for scalar indices.
 */
template <class Container>
class CIndirectView {
  const Container& container;
  const unsigned long* point;

 public:
  FORCEINLINE CIndirectView(const Container& c, const unsigned long* p) : container(c), point(p) {}

  template <class T, class... Ts>
  FORCEINLINE T get(unsigned long iVertex, Ts... args) const {
    return container.template get<T>(point[iVertex], args...);
  }
  template <class... Ts>
  FORCEINLINE auto operator()(unsigned long iVertex, Ts... args) const
      -> decltype(std::declval<const Container&>()(iVertex, args...)) {
    return container(point[iVertex], args...);
  }
};

/*!
 * \brief The Navier-Stokes variables of each type of flow variables.
 */
template <class VariableType>
struct CNSVariableOf;
template <>
struct CNSVariableOf<CEulerVariable> {
  using type = CNSVariable;
};
template <>
struct CNSVariableOf<CIncEulerVariable> {
  using type = CIncNSVariable;
};

/*!
 * \brief The ghost points of the vertices of a marker, whose primitives are imposed by the boundary
 * condition (see CFVMFlowSolverBase::characPrimVar), and whose secondary variables (real gas only) are
 * those of the ghost state, all other data mirrors the interior points.
 */
template <class VariableType>
struct CFlowGhostNodesT {
  const VariableType& nodes;
  const su2activematrix& primitive;
  const su2activematrix& secondary; /*!< \brief Indexed by vertex, not read for ideal gas. */
  const unsigned long* point;       /*!< \brief Interior point of each vertex. */

  template <class Container>
  FORCEINLINE CIndirectView<Container> Map(const Container& container) const {
    return {container, point};
  }
  /*--- The type is looked up on use, the flow variables of solvers without boundary kernels (NEMO) have none. ---*/
  FORCEINLINE const auto& NS() const { return static_cast<const typename CNSVariableOf<VariableType>::type&>(nodes); }

  FORCEINLINE const su2activematrix& GetPrimitive() const { return primitive; }
  FORCEINLINE auto GetGradientPrimitive() const { return Map(nodes.GetGradientPrimitive()); }
  FORCEINLINE const su2activematrix& GetSecondary() const { return secondary; }
  FORCEINLINE auto GetSensor() const { return Map(nodes.GetSensor()); }
  FORCEINLINE auto GetLambda() const { return Map(nodes.GetLambda()); }
  FORCEINLINE auto GetRoe_Dissipation() const { return Map(NS().GetRoe_Dissipation()); }
  FORCEINLINE auto GetTauWall() const { return Map(NS().GetTauWall()); }
  FORCEINLINE uint8_t outlierMitigation(unsigned long iVertex) const { return nodes.outlierMitigation(point[iVertex]); }
};
using CFlowGhostNodes = CFlowGhostNodesT<CEulerVariable>;

/*!
 * \brief Access to the members of the Navier-Stokes variables through the variables of a side.
 */
FORCEINLINE const CNSVariable& NSNodes(const CEulerVariable& nodes) { return static_cast<const CNSVariable&>(nodes); }
FORCEINLINE const CIncNSVariable& NSNodes(const CIncEulerVariable& nodes) {
  return static_cast<const CIncNSVariable&>(nodes);
}
template <class VariableType>
FORCEINLINE const CFlowGhostNodesT<VariableType>& NSNodes(const CFlowGhostNodesT<VariableType>& nodes) {
  return nodes;
}

/*!
 * \brief The sides of the vertices of a marker, i is the interior point and j its ghost.
 * \note The faces are the vertices, the normals point out of the domain and the coordinates of the
 * ghosts are those of the interior points reflected about the boundary (see CFVMFlowSolverBase::SetGhostState).
 */
template <class VariableType>
struct CFlowBoundarySidesT {
  using VariableI = VariableType;
  using VariableJ = CFlowGhostNodesT<VariableType>;

  const VariableType& nodes;
  const CGeometry& geometry;
  const VariableJ ghost;
  const su2activematrix& normals;
  const su2activematrix& ghostCoord;

  FORCEINLINE unsigned long PointI(unsigned long iVertex) const { return ghost.point[iVertex]; }
  FORCEINLINE unsigned long PointJ(unsigned long iVertex) const { return iVertex; }
  FORCEINLINE const VariableType& NodesI() const { return nodes; }
  FORCEINLINE const VariableJ& NodesJ() const { return ghost; }
  FORCEINLINE const su2activematrix& CoordI() const { return geometry.nodes->GetCoord(); }
  FORCEINLINE const su2activematrix& CoordJ() const { return ghostCoord; }
  FORCEINLINE const su2activematrix& GridVelI() const { return geometry.nodes->GetGridVel(); }
  FORCEINLINE auto GridVelJ() const { return ghost.Map(geometry.nodes->GetGridVel()); }
  FORCEINLINE const su2activematrix& Normals() const { return normals; }
  template <class Container>
  FORCEINLINE CIndirectView<Container> ContainerJ(const Container& container) const {
    return ghost.Map(container);
  }
};
using CFlowBoundarySides = CFlowBoundarySidesT<CEulerVariable>;
using CIncFlowBoundarySides = CFlowBoundarySidesT<CIncEulerVariable>;
