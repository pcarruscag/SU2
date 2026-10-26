/*!
 * \file CGeometry_tests.cpp
 * \brief Unit tests for CGeometry.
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
#include "../../UnitQuadTestCase.hpp"

std::unique_ptr<UnitQuadTestCase> testCase;

TEST_CASE("Geometry constructor", "[Geometry]") {
  cout.rdbuf(nullptr);

  testCase = std::unique_ptr<UnitQuadTestCase>(new UnitQuadTestCase());

  testCase->InitConfig();

  auto auxGeometry = std::unique_ptr<CGeometry>(new CPhysicalGeometry(testCase->config.get(), 0, 1));

  CHECK(auxGeometry->GetnPoint() == 125);
  CHECK(auxGeometry->GetnElem() == 64);
  CHECK(auxGeometry->GetnElemHexa() == 64);
  CHECK(auxGeometry->GetnEdge() == 0);
  CHECK(auxGeometry->GetnElemBound(0) == 16);
  CHECK(auxGeometry->GetnElemBound(5) == 16);

  testCase->geometry = std::unique_ptr<CGeometry>(new CPhysicalGeometry(auxGeometry.get(), testCase->config.get()));

  CHECK(testCase->geometry->GetnPoint() == 125);
  CHECK(testCase->geometry->GetnElem() == 64);
  CHECK(testCase->geometry->GetnElemHexa() == 64);
  CHECK(testCase->geometry->GetnEdge() == 0);
  CHECK(testCase->geometry->GetnElemBound(0) == 16);
  CHECK(testCase->geometry->GetnElemBound(5) == 16);

  cout.rdbuf(testCase->origBuf);
}

TEST_CASE("Set Send/Recv", "[Geometry]") {
  testCase->geometry->SetSendReceive(testCase->config.get());

  /*---- No check yet, since unit tests run in serial at the moment ---*/
}

TEST_CASE("Set Boundaries", "[Geometry]") {
  testCase->geometry->SetBoundaries(testCase->config.get());

  CHECK(testCase->config->GetMarkerAllKindBC(0) == CUSTOM_BOUNDARY);
  CHECK(testCase->config->GetMarkerAllKindBC(2) == HEAT_FLUX);
  CHECK(testCase->config->GetSolidWall(2));
  CHECK(testCase->config->GetSolidWall(3));
}

TEST_CASE("Set Point Connectivity", "[Geometry]") {
  testCase->geometry->SetPointConnectivity();

  CHECK(testCase->geometry->nodes->GetnElem(55) == 4);
  CHECK(testCase->geometry->nodes->GetElem(30, 2) == 16);
  CHECK(testCase->geometry->nodes->GetnNeighbor(3) == 4);
  CHECK(testCase->geometry->nodes->GetPoint(99, 2) == 98);
}

TEST_CASE("Set elem connectivity", "[Geometry]") {
  testCase->geometry->SetElementConnectivity();

  CHECK(testCase->geometry->elem[14]->GetnFaces() == 6);
  CHECK(testCase->geometry->elem[14]->GetNeighborElements(1) == 15);
}

TEST_CASE("Set bound volume", "[Geometry]") {
  testCase->geometry->SetBoundVolume();

  CHECK(testCase->geometry->bound[0][10]->GetDomainElement() == 40);
  CHECK(testCase->geometry->bound[4][10]->GetDomainElement() == 10);
}

TEST_CASE("Set Edges", "[Geometry]") {
  testCase->geometry->SetEdges();

  CHECK(testCase->geometry->edges->GetnNodes() == 2);
  CHECK(testCase->geometry->edges->GetNode(42, 0) == 15);
  CHECK(testCase->geometry->edges->GetNode(87, 1) == 57);
}

TEST_CASE("Set vertex", "[Geometry]") {
  testCase->geometry->SetVertex(testCase->config.get());

  CHECK(testCase->geometry->GetnVertex(0) == 25);
  CHECK(testCase->geometry->vertex[0][20]->GetNode() == 100);
  CHECK(testCase->geometry->nodes->GetVertex(100, 0) == 20);
  CHECK(testCase->geometry->nodes->GetVertex(1, 0) == -1);
}

TEST_CASE("Set control volume", "[Geometry]") {
  testCase->geometry->SetControlVolume(testCase->config.get(), ALLOCATE);

  CHECK(testCase->geometry->elem[42]->GetCG(0) == 0.625);
  CHECK(testCase->geometry->elem[3]->GetCG(1) == 0.125);
  CHECK(testCase->geometry->elem[25]->GetCG(2) == 0.375);

  CHECK(testCase->geometry->nodes->GetVolume(42) == Approx(0.015625));

  CHECK(testCase->geometry->edges->GetNormal(31)[0] == 0.03125);
  CHECK(testCase->geometry->edges->GetNormal(5)[1] == 0.0);
  CHECK(testCase->geometry->edges->GetNormal(11)[2] == 0.03125);

  CHECK(testCase->config->GetDomainVolume() == Approx(1.0));
}

TEST_CASE("Set bound control volume", "[Geometry]") {
  testCase->geometry->SetBoundControlVolume(testCase->config.get(), ALLOCATE);

  CHECK(testCase->geometry->bound[1][4]->GetCG(0) == 1.0);
  CHECK(testCase->geometry->bound[3][2]->GetCG(1) == 1.0);
  CHECK(testCase->geometry->bound[4][3]->GetCG(2) == 0.0);

  CHECK(testCase->geometry->vertex[0][4]->GetNormal()[0] == -0.0625);
  CHECK(testCase->geometry->vertex[3][2]->GetNormal()[1] == -0.0625);
  CHECK(testCase->geometry->vertex[5][3]->GetNormal()[2] == 0.03125);
}
