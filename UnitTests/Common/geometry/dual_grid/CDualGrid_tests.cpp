/*!
 * \file CDualGrid_tests.cpp
 * \brief Unit tests for the dual grid classes
 * \author T. Albring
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

#include "catch.hpp"
#include <sstream>
#include <iomanip>
#include "../../../Common/include/geometry/dual_grid/CEdge.hpp"
#include "../../../Common/include/geometry/dual_grid/CVertex.hpp"

TEST_CASE("Volume Computation", "[Dual Grid]") {
  su2double coordFaceiPoint[3];
  su2double coordFaceElemCG[3];
  su2double coordElemCG[3];
  su2double coordEdgeCG[3];
  su2double scaling = 100;

  coordFaceiPoint[0] = scaling * 0.664995;
  coordFaceiPoint[1] = scaling * 1.1462;
  coordFaceiPoint[2] = scaling * 0.00926223;
  coordFaceElemCG[0] = scaling * 0.655997;
  coordFaceElemCG[1] = scaling * 1.13054;
  coordFaceElemCG[2] = scaling * 0.00945181;
  coordElemCG[0] = scaling * 0.653846;
  coordElemCG[1] = scaling * 1.12927;
  coordElemCG[2] = scaling * 0.00835789;
  coordEdgeCG[0] = scaling * 0.664943;
  coordEdgeCG[1] = scaling * 1.14623;
  coordEdgeCG[2] = scaling * 0.00935524;

  SECTION("2D Edge") {
    su2double volume = CEdge::GetVolume(coordFaceiPoint, coordEdgeCG, coordElemCG);
    REQUIRE(volume == Approx(0.00607415));
  }

  SECTION("3D Edge") {
    su2double volume = CEdge::GetVolume(coordFaceiPoint, coordEdgeCG, coordFaceElemCG, coordElemCG);
    REQUIRE(volume == Approx(0.000546832));
  }

  CVertex vertex2d(0, 2);
  SECTION("2D Vertex") {
    vertex2d.SetNodesCoord(coordEdgeCG, coordElemCG);
    REQUIRE(vertex2d.GetNormal()[0] == Approx(-1.696));
    REQUIRE(vertex2d.GetNormal()[1] == Approx(1.1097));
  }

  CVertex vertex3d(0, 3);
  SECTION("3D Vertex") {
    vertex3d.SetNodesCoord(coordEdgeCG, coordFaceElemCG, coordElemCG);
    REQUIRE(vertex3d.GetNormal()[0] == Approx(-0.0864312));
    REQUIRE(vertex3d.GetNormal()[1] == Approx(0.0499696));
    REQUIRE(vertex3d.GetNormal()[2] == Approx(0.111938));
  }
}
