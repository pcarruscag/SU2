/*!
 * \file CCGNSElementType.cpp
 * \brief Class that converts the CGNS element definitions to the SU2 standard.
 * \author E. van der Weide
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

#ifdef HAVE_CGNS
#include "../../../include/geometry/meshreader/CCGNSElementType.hpp"
#include "../../../include/option_structure.hpp"

#include <cmath>
#include <climits>
#include <algorithm>

using namespace std;

void CCGNSElementType::CGNSToSU2(const ElementType_t elemType, const unsigned long globalID, const cgsize_t* connCGNS,
                                 std::vector<unsigned long>& connSU2) {
  /*--- Clear the contents of connSU2. ---*/
  connSU2.clear();

  /*--- Search in the stored elements if the current element type is present. ---*/
  unsigned long ind;
  for (ind = 0; ind < cgnsTypeStored.size(); ++ind)
    if (elemType == cgnsTypeStored[ind]) break;

  /*--- If the element type is not present in the stored element types,
        create the data. ---*/
  if (ind == cgnsTypeStored.size()) {
    /*--- Call the appropriate routine to determine the actual data. ---*/
    unsigned short vtkType, nPoly, nDOFs;
    vector<unsigned short> sU2ToCGNS;

    switch (elemType) {
      case NODE:
        CreateDataNODE(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case BAR_2:
        CreateDataBAR2(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case BAR_3:
        CreateDataBAR3(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case BAR_4:
        CreateDataBAR4(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case BAR_5:
        CreateDataBAR5(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case TRI_3:
        CreateDataTRI3(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case TRI_6:
        CreateDataTRI6(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case TRI_10:
        CreateDataTRI10(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case TRI_15:
        CreateDataTRI15(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case QUAD_4:
        CreateDataQUAD4(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case QUAD_9:
        CreateDataQUAD9(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case QUAD_16:
        CreateDataQUAD16(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case QUAD_25:
        CreateDataQUAD25(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case TETRA_4:
        CreateDataTETRA4(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case TETRA_10:
        CreateDataTETRA10(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case TETRA_20:
        CreateDataTETRA20(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case TETRA_35:
        CreateDataTETRA35(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case PYRA_5:
        CreateDataPYRA5(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case PYRA_14:
        CreateDataPYRA14(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case PYRA_30:
        CreateDataPYRA30(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case PYRA_55:
        CreateDataPYRA55(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case PENTA_6:
        CreateDataPENTA6(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case PENTA_18:
        CreateDataPENTA18(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case PENTA_40:
        CreateDataPENTA40(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case PENTA_75:
        CreateDataPENTA75(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case HEXA_8:
        CreateDataHEXA8(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case HEXA_27:
        CreateDataHEXA27(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case HEXA_64:
        CreateDataHEXA64(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;
      case HEXA_125:
        CreateDataHEXA125(vtkType, nPoly, nDOFs, sU2ToCGNS);
        break;

      default:
        ostringstream message;
        message << "CGNS element type " << elemType << " not supported.";
        SU2_MPI::Error(message.str(), CURRENT_FUNCTION);
    }

    /*--- Store the data just created at the end of the corresponding vectors. ---*/
    cgnsTypeStored.push_back(elemType);
    vtkTypeStored.push_back(vtkType);
    nPolyStored.push_back(nPoly);
    nDOFsStored.push_back(nDOFs);
    sU2ToCGNSStored.push_back(sU2ToCGNS);
  }

  /*--- Allocate the memory for connSU2 and store the meta data. ---*/
  connSU2.resize(nDOFsStored[ind] + 5);

  connSU2[0] = vtkTypeStored[ind];
  connSU2[1] = nPolyStored[ind];
  connSU2[2] = nPolyStored[ind];
  connSU2[3] = nDOFsStored[ind];
  connSU2[4] = globalID;

  /*--- Loop over the DOFs and convert the connectivity from CGNS to SU2
        format. Keep in mind that CGNS start the numbering at 1 while
        SU2 starts at 0. ---*/
  for (unsigned short i = 0; i < nDOFsStored[ind]; ++i) connSU2[i + 5] = connCGNS[sU2ToCGNSStored[ind][i]] - 1;
}

/*------------------------------------------------------------------------*/
/*--- Below this line there are only the conversion routines between   ---*/
/*--- CGNS and SU2 format for the specific elements.                   ---*/
/*------------------------------------------------------------------------*/

void CCGNSElementType::CreateDataNODE(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                      vector<unsigned short>& sU2ToCGNS) {
  /* Set the required data for a NODE. */
  vtkType = VERTEX;
  nPoly = 0;
  nDOFs = 1;
  sU2ToCGNS.push_back(0);
}

void CCGNSElementType::CreateDataBAR2(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                      vector<unsigned short>& sU2ToCGNS) {
  /* The BAR_2 element is a linear element. The numbering of the nodes is
     the same for CGNS and SU2. */
  vtkType = LINE;
  nPoly = 1;
  nDOFs = 2;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 1;
}

void CCGNSElementType::CreateDataBAR3(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                      vector<unsigned short>& sU2ToCGNS) {
  /* The BAR_3 element is a quadratic element. SU2 numbers to nodes with
     increasing parametric value, while in CGNS the internal node is
     numbered last. */
  vtkType = LINE;
  nPoly = 2;
  nDOFs = 3;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 2;
  sU2ToCGNS[2] = 1;
}

void CCGNSElementType::CreateDataBAR4(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                      vector<unsigned short>& sU2ToCGNS) {
  /* The BAR_4 element is a cubic element. SU2 numbers to nodes with
     increasing parametric value, while in CGNS the internal nodes are
     numbered last. */
  vtkType = LINE;
  nPoly = 3;
  nDOFs = 4;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 2;
  sU2ToCGNS[2] = 3;
  sU2ToCGNS[3] = 1;
}

void CCGNSElementType::CreateDataBAR5(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                      vector<unsigned short>& sU2ToCGNS) {
  /* The BAR_5 element is a quartic element. SU2 numbers to nodes with
     increasing parametric value, while in CGNS the internal nodes are
     numbered last. */
  vtkType = LINE;
  nPoly = 4;
  nDOFs = 5;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 2;
  sU2ToCGNS[2] = 3;
  sU2ToCGNS[3] = 4;
  sU2ToCGNS[4] = 1;
}

void CCGNSElementType::CreateDataTRI3(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                      vector<unsigned short>& sU2ToCGNS) {
  /* The TRI_3 element is a linear triangle. The node numbering is the same
     in SU2 and CGNS. */
  vtkType = TRIANGLE;
  nPoly = 1;
  nDOFs = 3;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 1;
  sU2ToCGNS[2] = 2;
}

void CCGNSElementType::CreateDataTRI6(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                      vector<unsigned short>& sU2ToCGNS) {
  /* The TRI_6 element is a quadratic triangle. In CGNS the nodes are numbered
     as follows: - First the vertex nodes.
                 - Second the edge nodes.
                 - Third the face nodes (not present for TRI_6).
     In SU2 the node numbering takes place along increasing i- and j-lines,
     where the i-direction is defined from node 0 to 1 and the j-direction
     from node 0 along the other edge. */
  vtkType = TRIANGLE;
  nPoly = 2;
  nDOFs = 6;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 3;
  sU2ToCGNS[2] = 1;
  sU2ToCGNS[3] = 5;
  sU2ToCGNS[4] = 4;
  sU2ToCGNS[5] = 2;
}

void CCGNSElementType::CreateDataTRI10(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                       vector<unsigned short>& sU2ToCGNS) {
  /* The TRI_10 element is a cubic triangle. In CGNS the nodes are numbered
     as follows: - First the vertex nodes.
                 - Second the edge nodes.
                 - Third the face nodes.
     In SU2 the node numbering takes place along increasing i- and j-lines,
     where the i-direction is defined from node 0 to 1 and the j-direction
     from node 0 along the other edge. */
  vtkType = TRIANGLE;
  nPoly = 3;
  nDOFs = 10;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 3;
  sU2ToCGNS[2] = 4;
  sU2ToCGNS[3] = 1;
  sU2ToCGNS[4] = 8;
  sU2ToCGNS[5] = 9;
  sU2ToCGNS[6] = 5;
  sU2ToCGNS[7] = 7;
  sU2ToCGNS[8] = 6;
  sU2ToCGNS[9] = 2;
}

void CCGNSElementType::CreateDataTRI15(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                       vector<unsigned short>& sU2ToCGNS) {
  /* The TRI_15 element is a quartic triangle. In CGNS the nodes are numbered
     as follows: - First the vertex nodes.
                 - Second the edge nodes.
                 - Third the face nodes.
     In SU2 the node numbering takes place along increasing i- and j-lines,
     where the i-direction is defined from node 0 to 1 and the j-direction
     from node 0 along the other edge.
     Also note that in the CGNS standard the face nodes are not placed at
     the location for uniform spacing. This effect is currently ignored,
     i.e. it is assumed that the spacing in parameter space is uniform. */
  vtkType = TRIANGLE;
  nPoly = 4;
  nDOFs = 15;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 3;
  sU2ToCGNS[2] = 4;
  sU2ToCGNS[3] = 5;
  sU2ToCGNS[4] = 1;
  sU2ToCGNS[5] = 11;
  sU2ToCGNS[6] = 12;
  sU2ToCGNS[7] = 13;
  sU2ToCGNS[8] = 6;
  sU2ToCGNS[9] = 10;
  sU2ToCGNS[10] = 14;
  sU2ToCGNS[11] = 7;
  sU2ToCGNS[12] = 9;
  sU2ToCGNS[13] = 8;
  sU2ToCGNS[14] = 2;
}

void CCGNSElementType::CreateDataQUAD4(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                       vector<unsigned short>& sU2ToCGNS) {
  /* The QUAD_4 element is a linear quadrilateral. In CGNS the nodes are
     numbered as follows: - First the vertex nodes.
                          - Second the edge nodes (not present for QUAD_4).
                          - Third the face nodes (not present for QUAD_4).
     In SU2 the node numbering takes place along increasing i- and j-lines,
     where the i-direction is defined from node 0 to 1 and the j-direction
     from node 0 along the other edge. */
  vtkType = QUADRILATERAL;
  nPoly = 1;
  nDOFs = 4;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 1;
  sU2ToCGNS[2] = 3;
  sU2ToCGNS[3] = 2;
}

void CCGNSElementType::CreateDataQUAD9(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                       vector<unsigned short>& sU2ToCGNS) {
  /* The QUAD_9 element is a quadratic quadrilateral. In CGNS the nodes are
     numbered as follows: - First the vertex nodes.
                          - Second the edge nodes.
                          - Third the face nodes.
     In SU2 the node numbering takes place along increasing i- and j-lines,
     where the i-direction is defined from node 0 to 1 and the j-direction
     from node 0 along the other edge. */
  vtkType = QUADRILATERAL;
  nPoly = 2;
  nDOFs = 9;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 4;
  sU2ToCGNS[2] = 1;
  sU2ToCGNS[3] = 7;
  sU2ToCGNS[4] = 8;
  sU2ToCGNS[5] = 5;
  sU2ToCGNS[6] = 3;
  sU2ToCGNS[7] = 6;
  sU2ToCGNS[8] = 2;
}

void CCGNSElementType::CreateDataQUAD16(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                        vector<unsigned short>& sU2ToCGNS) {
  /* The QUAD_16 element is a cubic quadrilateral. In CGNS the nodes are
     numbered as follows: - First the vertex nodes.
                          - Second the edge nodes.
                          - Third the face nodes.
     In SU2 the node numbering takes place along increasing i- and j-lines,
     where the i-direction is defined from node 0 to 1 and the j-direction
     from node 0 along the other edge. */
  vtkType = QUADRILATERAL;
  nPoly = 3;
  nDOFs = 16;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 4;
  sU2ToCGNS[2] = 5;
  sU2ToCGNS[3] = 1;
  sU2ToCGNS[4] = 11;
  sU2ToCGNS[5] = 12;
  sU2ToCGNS[6] = 13;
  sU2ToCGNS[7] = 6;
  sU2ToCGNS[8] = 10;
  sU2ToCGNS[9] = 15;
  sU2ToCGNS[10] = 14;
  sU2ToCGNS[11] = 7;
  sU2ToCGNS[12] = 3;
  sU2ToCGNS[13] = 9;
  sU2ToCGNS[14] = 8;
  sU2ToCGNS[15] = 2;
}

void CCGNSElementType::CreateDataQUAD25(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                        vector<unsigned short>& sU2ToCGNS) {
  /* The QUAD_25 element is a quartic quadrilateral. In CGNS the nodes are
     numbered as follows: - First the vertex nodes.
                          - Second the edge nodes.
                          - Third the face nodes.
     In SU2 the node numbering takes place along increasing i- and j-lines,
     where the i-direction is defined from node 0 to 1 and the j-direction
     from node 0 along the other edge. */
  vtkType = QUADRILATERAL;
  nPoly = 4;
  nDOFs = 25;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 4;
  sU2ToCGNS[2] = 5;
  sU2ToCGNS[3] = 6;
  sU2ToCGNS[4] = 1;
  sU2ToCGNS[5] = 15;
  sU2ToCGNS[6] = 16;
  sU2ToCGNS[7] = 17;
  sU2ToCGNS[8] = 18;
  sU2ToCGNS[9] = 7;
  sU2ToCGNS[10] = 14;
  sU2ToCGNS[11] = 23;
  sU2ToCGNS[12] = 24;
  sU2ToCGNS[13] = 19;
  sU2ToCGNS[14] = 8;
  sU2ToCGNS[15] = 13;
  sU2ToCGNS[16] = 22;
  sU2ToCGNS[17] = 21;
  sU2ToCGNS[18] = 20;
  sU2ToCGNS[19] = 9;
  sU2ToCGNS[20] = 3;
  sU2ToCGNS[21] = 12;
  sU2ToCGNS[22] = 11;
  sU2ToCGNS[23] = 10;
  sU2ToCGNS[24] = 2;
}

void CCGNSElementType::CreateDataTETRA4(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                        vector<unsigned short>& sU2ToCGNS) {
  /* The TETRA_4 element is a linear tetrahedron. The node numbering is
     the same in SU2 and CGNS. */
  vtkType = TETRAHEDRON;
  nPoly = 1;
  nDOFs = 4;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 1;
  sU2ToCGNS[2] = 2;
  sU2ToCGNS[3] = 3;
}

void CCGNSElementType::CreateDataTETRA10(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                         vector<unsigned short>& sU2ToCGNS) {
  /* The TETRA_10 element is a quadratic tetrahedron. In CGNS the nodes are
     numbered as follows: - First the vertex nodes.
                          - Second the edge nodes.
                          - Third the face nodes (not present in TETRA_10).
                          - Fourth the volume nodes (not present in TETRA_10).
     In SU2 the node numbering takes place along increasing i-, j- and k-lines,
     where the i-direction is defined from node 0 to 1 and the j-direction
     from node 0 along the second edge and the k-direction from node 0 along
     the third edge. */
  vtkType = TETRAHEDRON;
  nPoly = 2;
  nDOFs = 10;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 4;
  sU2ToCGNS[2] = 1;
  sU2ToCGNS[3] = 6;
  sU2ToCGNS[4] = 5;
  sU2ToCGNS[5] = 2;
  sU2ToCGNS[6] = 7;
  sU2ToCGNS[7] = 8;
  sU2ToCGNS[8] = 9;
  sU2ToCGNS[9] = 3;
}

void CCGNSElementType::CreateDataTETRA20(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                         vector<unsigned short>& sU2ToCGNS) {
  /* The TETRA_20 element is a cubic tetrahedron. In CGNS the nodes are
     numbered as follows: - First the vertex nodes.
                          - Second the edge nodes.
                          - Third the face nodes.
                          - Fourth the volume nodes (not present in TETRA_20).
     In SU2 the node numbering takes place along increasing i-, j- and k-lines,
     where the i-direction is defined from node 0 to 1 and the j-direction
     from node 0 along the second edge and the k-direction from node 0 along
     the third edge. */
  vtkType = TETRAHEDRON;
  nPoly = 3;
  nDOFs = 20;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 4;
  sU2ToCGNS[2] = 5;
  sU2ToCGNS[3] = 1;
  sU2ToCGNS[4] = 9;
  sU2ToCGNS[5] = 16;
  sU2ToCGNS[6] = 6;
  sU2ToCGNS[7] = 8;
  sU2ToCGNS[8] = 7;
  sU2ToCGNS[9] = 2;
  sU2ToCGNS[10] = 10;
  sU2ToCGNS[11] = 17;
  sU2ToCGNS[12] = 12;
  sU2ToCGNS[13] = 19;
  sU2ToCGNS[14] = 18;
  sU2ToCGNS[15] = 14;
  sU2ToCGNS[16] = 11;
  sU2ToCGNS[17] = 13;
  sU2ToCGNS[18] = 15;
  sU2ToCGNS[19] = 3;
}

void CCGNSElementType::CreateDataTETRA35(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                         vector<unsigned short>& sU2ToCGNS) {
  /* The TETRA_35 element is a quartic tetrahedron. In CGNS the nodes are
     numbered as follows: - First the vertex nodes.
                          - Second the edge nodes.
                          - Third the face nodes.
                          - Fourth the volume nodes.
     In SU2 the node numbering takes place along increasing i-, j- and k-lines,
     where the i-direction is defined from node 0 to 1 and the j-direction
     from node 0 along the second edge and the k-direction from node 0 along
     the third edge. Also note that in the CGNS standard the face and volume
     nodes are not placed at the location for uniform spacing. This effect is
     currently ignored, i.e. it is assumed that the spacing in parameter space
     is uniform. */
  vtkType = TETRAHEDRON;
  nPoly = 4;
  nDOFs = 35;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 4;
  sU2ToCGNS[2] = 5;
  sU2ToCGNS[3] = 6;
  sU2ToCGNS[4] = 1;
  sU2ToCGNS[5] = 12;
  sU2ToCGNS[6] = 22;
  sU2ToCGNS[7] = 23;
  sU2ToCGNS[8] = 7;
  sU2ToCGNS[9] = 11;
  sU2ToCGNS[10] = 24;
  sU2ToCGNS[11] = 8;
  sU2ToCGNS[12] = 10;
  sU2ToCGNS[13] = 9;
  sU2ToCGNS[14] = 2;
  sU2ToCGNS[15] = 13;
  sU2ToCGNS[16] = 25;
  sU2ToCGNS[17] = 26;
  sU2ToCGNS[18] = 16;
  sU2ToCGNS[19] = 32;
  sU2ToCGNS[20] = 34;
  sU2ToCGNS[21] = 28;
  sU2ToCGNS[22] = 31;
  sU2ToCGNS[23] = 29;
  sU2ToCGNS[24] = 19;
  sU2ToCGNS[25] = 14;
  sU2ToCGNS[26] = 27;
  sU2ToCGNS[27] = 17;
  sU2ToCGNS[28] = 33;
  sU2ToCGNS[29] = 30;
  sU2ToCGNS[30] = 20;
  sU2ToCGNS[31] = 15;
  sU2ToCGNS[32] = 18;
  sU2ToCGNS[33] = 21;
  sU2ToCGNS[34] = 3;
}

void CCGNSElementType::CreateDataPYRA5(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                       vector<unsigned short>& sU2ToCGNS) {
  /* The PYRA_5 element is a linear pyramid. In CGNS the nodes are
     numbered as follows: - First the vertex nodes.
                          - Second the edge nodes (not present in PYRA_5).
                          - Third the face nodes (not present in PYRA_5).
                          - Fourth the volume nodes (not present in PYRA_5).
     In SU2 the node numbering takes place along increasing i-, j- and k-lines,
     where the i-direction is defined from node 0 to 1 and the j-direction
     from node 0 along the second edge and the k-direction from node 0 along
     the third edge. */
  vtkType = PYRAMID;
  nPoly = 1;
  nDOFs = 5;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 1;
  sU2ToCGNS[2] = 3;
  sU2ToCGNS[3] = 2;
  sU2ToCGNS[4] = 4;
}

void CCGNSElementType::CreateDataPYRA14(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                        vector<unsigned short>& sU2ToCGNS) {
  /* The PYRA_14 element is a quadratic pyramid. In CGNS the nodes are
     numbered as follows: - First the vertex nodes.
                          - Second the edge nodes.
                          - Third the face nodes.
                          - Fourth the volume nodes (not present in PYRA_14).
     In SU2 the node numbering takes place along increasing i-, j- and k-lines,
     where the i-direction is defined from node 0 to 1 and the j-direction
     from node 0 along the second edge and the k-direction from node 0 along
     the third edge. */
  vtkType = PYRAMID;
  nPoly = 2;
  nDOFs = 14;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 5;
  sU2ToCGNS[2] = 1;
  sU2ToCGNS[3] = 8;
  sU2ToCGNS[4] = 13;
  sU2ToCGNS[5] = 6;
  sU2ToCGNS[6] = 3;
  sU2ToCGNS[7] = 7;
  sU2ToCGNS[8] = 2;
  sU2ToCGNS[9] = 9;
  sU2ToCGNS[10] = 10;
  sU2ToCGNS[11] = 12;
  sU2ToCGNS[12] = 11;
  sU2ToCGNS[13] = 4;
}

void CCGNSElementType::CreateDataPYRA30(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                        vector<unsigned short>& sU2ToCGNS) {
  /* The PYRA_30 element is a cubic pyramid. In CGNS the nodes are
     numbered as follows: - First the vertex nodes.
                          - Second the edge nodes.
                          - Third the face nodes.
                          - Fourth the volume nodes.
     In SU2 the node numbering takes place along increasing i-, j- and k-lines,
     where the i-direction is defined from node 0 to 1 and the j-direction
     from node 0 along the second edge and the k-direction from node 0 along
     the third edge. */
  vtkType = PYRAMID;
  nPoly = 3;
  nDOFs = 30;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 5;
  sU2ToCGNS[2] = 6;
  sU2ToCGNS[3] = 1;
  sU2ToCGNS[4] = 12;
  sU2ToCGNS[5] = 21;
  sU2ToCGNS[6] = 22;
  sU2ToCGNS[7] = 7;
  sU2ToCGNS[8] = 11;
  sU2ToCGNS[9] = 24;
  sU2ToCGNS[10] = 23;
  sU2ToCGNS[11] = 8;
  sU2ToCGNS[12] = 3;
  sU2ToCGNS[13] = 10;
  sU2ToCGNS[14] = 9;
  sU2ToCGNS[15] = 2;
  sU2ToCGNS[16] = 13;
  sU2ToCGNS[17] = 25;
  sU2ToCGNS[18] = 15;
  sU2ToCGNS[19] = 28;
  sU2ToCGNS[20] = 29;
  sU2ToCGNS[21] = 26;
  sU2ToCGNS[22] = 19;
  sU2ToCGNS[23] = 27;
  sU2ToCGNS[24] = 17;
  sU2ToCGNS[25] = 14;
  sU2ToCGNS[26] = 16;
  sU2ToCGNS[27] = 20;
  sU2ToCGNS[28] = 18;
  sU2ToCGNS[29] = 4;
}

void CCGNSElementType::CreateDataPYRA55(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                        vector<unsigned short>& sU2ToCGNS) {
  /* The PYRA_55 element is a quartic pyramid. In CGNS the nodes are
     numbered as follows: - First the vertex nodes.
                          - Second the edge nodes.
                          - Third the face nodes.
                          - Fourth the volume nodes.
     In SU2 the node numbering takes place along increasing i-, j- and k-lines,
     where the i-direction is defined from node 0 to 1 and the j-direction
     from node 0 along the second edge and the k-direction from node 0 along
     the third edge. Also note that in the CGNS standard the triangular face
     and volume nodes are not placed at the location for uniform spacing. This
     effect is currently ignored, i.e. it is assumed that the spacing in
     parameter space is uniform.*/
  vtkType = PYRAMID;
  nPoly = 4;
  nDOFs = 55;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 5;
  sU2ToCGNS[2] = 6;
  sU2ToCGNS[3] = 7;
  sU2ToCGNS[4] = 1;
  sU2ToCGNS[5] = 16;
  sU2ToCGNS[6] = 29;
  sU2ToCGNS[7] = 30;
  sU2ToCGNS[8] = 31;
  sU2ToCGNS[9] = 8;
  sU2ToCGNS[10] = 15;
  sU2ToCGNS[11] = 36;
  sU2ToCGNS[12] = 37;
  sU2ToCGNS[13] = 32;
  sU2ToCGNS[14] = 9;
  sU2ToCGNS[15] = 14;
  sU2ToCGNS[16] = 35;
  sU2ToCGNS[17] = 34;
  sU2ToCGNS[18] = 33;
  sU2ToCGNS[19] = 10;
  sU2ToCGNS[20] = 3;
  sU2ToCGNS[21] = 13;
  sU2ToCGNS[22] = 12;
  sU2ToCGNS[23] = 11;
  sU2ToCGNS[24] = 2;
  sU2ToCGNS[25] = 17;
  sU2ToCGNS[26] = 38;
  sU2ToCGNS[27] = 39;
  sU2ToCGNS[28] = 20;
  sU2ToCGNS[29] = 48;
  sU2ToCGNS[30] = 50;
  sU2ToCGNS[31] = 51;
  sU2ToCGNS[32] = 41;
  sU2ToCGNS[33] = 47;
  sU2ToCGNS[34] = 53;
  sU2ToCGNS[35] = 52;
  sU2ToCGNS[36] = 42;
  sU2ToCGNS[37] = 26;
  sU2ToCGNS[38] = 45;
  sU2ToCGNS[39] = 44;
  sU2ToCGNS[40] = 23;
  sU2ToCGNS[41] = 18;
  sU2ToCGNS[42] = 40;
  sU2ToCGNS[43] = 21;
  sU2ToCGNS[44] = 49;
  sU2ToCGNS[45] = 54;
  sU2ToCGNS[46] = 43;
  sU2ToCGNS[47] = 27;
  sU2ToCGNS[48] = 46;
  sU2ToCGNS[49] = 24;
  sU2ToCGNS[50] = 19;
  sU2ToCGNS[51] = 22;
  sU2ToCGNS[52] = 28;
  sU2ToCGNS[53] = 25;
  sU2ToCGNS[54] = 4;
}

void CCGNSElementType::CreateDataPENTA6(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                        vector<unsigned short>& sU2ToCGNS) {
  /* The PENTA_6 element is a linear prism. The node numbering is
     the same in SU2 and CGNS. */
  vtkType = PRISM;
  nPoly = 1;
  nDOFs = 6;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 1;
  sU2ToCGNS[2] = 2;
  sU2ToCGNS[3] = 3;
  sU2ToCGNS[4] = 4;
  sU2ToCGNS[5] = 5;
}

void CCGNSElementType::CreateDataPENTA18(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                         vector<unsigned short>& sU2ToCGNS) {
  /* The PENTA_18 element is a quadratic prism. In CGNS the nodes are
     numbered as follows: - First the vertex nodes.
                          - Second the edge nodes.
                          - Third the face nodes.
                          - Fourth the volume nodes (not present in PENTA_18).
     In SU2 the node numbering takes place along increasing i-, j- and k-lines,
     where the i-direction is defined from node 0 to 1 and the j-direction
     from node 0 along the second edge and the k-direction from node 0 along
     the third edge. */
  vtkType = PRISM;
  nPoly = 2;
  nDOFs = 18;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 6;
  sU2ToCGNS[2] = 1;
  sU2ToCGNS[3] = 8;
  sU2ToCGNS[4] = 7;
  sU2ToCGNS[5] = 2;
  sU2ToCGNS[6] = 9;
  sU2ToCGNS[7] = 15;
  sU2ToCGNS[8] = 10;
  sU2ToCGNS[9] = 17;
  sU2ToCGNS[10] = 16;
  sU2ToCGNS[11] = 11;
  sU2ToCGNS[12] = 3;
  sU2ToCGNS[13] = 12;
  sU2ToCGNS[14] = 4;
  sU2ToCGNS[15] = 14;
  sU2ToCGNS[16] = 13;
  sU2ToCGNS[17] = 5;
}

void CCGNSElementType::CreateDataPENTA40(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                         vector<unsigned short>& sU2ToCGNS) {
  /* The PENTA_40 element is a cubic prism. In CGNS the nodes are
     numbered as follows: - First the vertex nodes.
                          - Second the edge nodes.
                          - Third the face nodes.
                          - Fourth the volume nodes.
     In SU2 the node numbering takes place along increasing i-, j- and k-lines,
     where the i-direction is defined from node 0 to 1 and the j-direction
     from node 0 along the second edge and the k-direction from node 0 along
     the third edge. */
  vtkType = PRISM;
  nPoly = 3;
  nDOFs = 40;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 6;
  sU2ToCGNS[2] = 7;
  sU2ToCGNS[3] = 1;
  sU2ToCGNS[4] = 11;
  sU2ToCGNS[5] = 24;
  sU2ToCGNS[6] = 8;
  sU2ToCGNS[7] = 10;
  sU2ToCGNS[8] = 9;
  sU2ToCGNS[9] = 2;
  sU2ToCGNS[10] = 12;
  sU2ToCGNS[11] = 25;
  sU2ToCGNS[12] = 26;
  sU2ToCGNS[13] = 14;
  sU2ToCGNS[14] = 34;
  sU2ToCGNS[15] = 38;
  sU2ToCGNS[16] = 29;
  sU2ToCGNS[17] = 33;
  sU2ToCGNS[18] = 30;
  sU2ToCGNS[19] = 16;
  sU2ToCGNS[20] = 13;
  sU2ToCGNS[21] = 28;
  sU2ToCGNS[22] = 27;
  sU2ToCGNS[23] = 15;
  sU2ToCGNS[24] = 35;
  sU2ToCGNS[25] = 39;
  sU2ToCGNS[26] = 32;
  sU2ToCGNS[27] = 36;
  sU2ToCGNS[28] = 31;
  sU2ToCGNS[29] = 17;
  sU2ToCGNS[30] = 3;
  sU2ToCGNS[31] = 18;
  sU2ToCGNS[32] = 19;
  sU2ToCGNS[33] = 4;
  sU2ToCGNS[34] = 23;
  sU2ToCGNS[35] = 37;
  sU2ToCGNS[36] = 20;
  sU2ToCGNS[37] = 22;
  sU2ToCGNS[38] = 21;
  sU2ToCGNS[39] = 5;
}

void CCGNSElementType::CreateDataPENTA75(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                         vector<unsigned short>& sU2ToCGNS) {
  /* The PENTA_75 element is a quartic prism. In CGNS the nodes are
     numbered as follows: - First the vertex nodes.
                          - Second the edge nodes.
                          - Third the face nodes.
                          - Fourth the volume nodes.
     In SU2 the node numbering takes place along increasing i-, j- and k-lines,
     where the i-direction is defined from node 0 to 1 and the j-direction
     from node 0 along the second edge and the k-direction from node 0 along
     the third edge. Also note that in the CGNS standard the triangular face
     and volume nodes are not placed at the location for uniform spacing. This
     effect is currently ignored, i.e. it is assumed that the spacing in
     parameter space is uniform. */
  vtkType = PRISM;
  nPoly = 4;
  nDOFs = 75;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 6;
  sU2ToCGNS[2] = 7;
  sU2ToCGNS[3] = 8;
  sU2ToCGNS[4] = 1;
  sU2ToCGNS[5] = 14;
  sU2ToCGNS[6] = 33;
  sU2ToCGNS[7] = 34;
  sU2ToCGNS[8] = 9;
  sU2ToCGNS[9] = 13;
  sU2ToCGNS[10] = 35;
  sU2ToCGNS[11] = 10;
  sU2ToCGNS[12] = 12;
  sU2ToCGNS[13] = 11;
  sU2ToCGNS[14] = 2;
  sU2ToCGNS[15] = 15;
  sU2ToCGNS[16] = 36;
  sU2ToCGNS[17] = 37;
  sU2ToCGNS[18] = 38;
  sU2ToCGNS[19] = 18;
  sU2ToCGNS[20] = 56;
  sU2ToCGNS[21] = 66;
  sU2ToCGNS[22] = 67;
  sU2ToCGNS[23] = 45;
  sU2ToCGNS[24] = 55;
  sU2ToCGNS[25] = 68;
  sU2ToCGNS[26] = 46;
  sU2ToCGNS[27] = 54;
  sU2ToCGNS[28] = 47;
  sU2ToCGNS[29] = 21;
  sU2ToCGNS[30] = 16;
  sU2ToCGNS[31] = 43;
  sU2ToCGNS[32] = 44;
  sU2ToCGNS[33] = 39;
  sU2ToCGNS[34] = 19;
  sU2ToCGNS[35] = 57;
  sU2ToCGNS[36] = 69;
  sU2ToCGNS[37] = 70;
  sU2ToCGNS[38] = 52;
  sU2ToCGNS[39] = 62;
  sU2ToCGNS[40] = 71;
  sU2ToCGNS[41] = 53;
  sU2ToCGNS[42] = 61;
  sU2ToCGNS[43] = 48;
  sU2ToCGNS[44] = 22;
  sU2ToCGNS[45] = 17;
  sU2ToCGNS[46] = 42;
  sU2ToCGNS[47] = 41;
  sU2ToCGNS[48] = 40;
  sU2ToCGNS[49] = 20;
  sU2ToCGNS[50] = 58;
  sU2ToCGNS[51] = 72;
  sU2ToCGNS[52] = 73;
  sU2ToCGNS[53] = 51;
  sU2ToCGNS[54] = 59;
  sU2ToCGNS[55] = 74;
  sU2ToCGNS[56] = 50;
  sU2ToCGNS[57] = 60;
  sU2ToCGNS[58] = 49;
  sU2ToCGNS[59] = 23;
  sU2ToCGNS[60] = 3;
  sU2ToCGNS[61] = 24;
  sU2ToCGNS[62] = 25;
  sU2ToCGNS[63] = 26;
  sU2ToCGNS[64] = 4;
  sU2ToCGNS[65] = 32;
  sU2ToCGNS[66] = 63;
  sU2ToCGNS[67] = 64;
  sU2ToCGNS[68] = 27;
  sU2ToCGNS[69] = 31;
  sU2ToCGNS[70] = 65;
  sU2ToCGNS[71] = 28;
  sU2ToCGNS[72] = 30;
  sU2ToCGNS[73] = 29;
  sU2ToCGNS[74] = 5;
}

void CCGNSElementType::CreateDataHEXA8(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                       vector<unsigned short>& sU2ToCGNS) {
  /* The HEXA_8 element is a linear hexahedron. In CGNS the nodes are
     numbered as follows: - First the vertex nodes.
                          - Second the edge nodes (not present in HEXA_8).
                          - Third the face nodes (not present in HEXA_8).
                          - Fourth the volume nodes (not present in HEXA_8).
     In SU2 the node numbering takes place along increasing i-, j- and k-lines,
     where the i-direction is defined from node 0 to 1 and the j-direction
     from node 0 along the second edge and the k-direction from node 0 along
     the third edge. */
  vtkType = HEXAHEDRON;
  nPoly = 1;
  nDOFs = 8;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 1;
  sU2ToCGNS[2] = 3;
  sU2ToCGNS[3] = 2;
  sU2ToCGNS[4] = 4;
  sU2ToCGNS[5] = 5;
  sU2ToCGNS[6] = 7;
  sU2ToCGNS[7] = 6;
}

void CCGNSElementType::CreateDataHEXA27(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                        vector<unsigned short>& sU2ToCGNS) {
  /* The HEXA_27 element is a quadratic hexahedron. In CGNS the nodes are
     numbered as follows: - First the vertex nodes.
                          - Second the edge nodes.
                          - Third the face nodes.
                          - Fourth the volume nodes.
     In SU2 the node numbering takes place along increasing i-, j- and k-lines,
     where the i-direction is defined from node 0 to 1 and the j-direction
     from node 0 along the second edge and the k-direction from node 0 along
     the third edge. */
  vtkType = HEXAHEDRON;
  nPoly = 2;
  nDOFs = 27;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 8;
  sU2ToCGNS[2] = 1;
  sU2ToCGNS[3] = 11;
  sU2ToCGNS[4] = 20;
  sU2ToCGNS[5] = 9;
  sU2ToCGNS[6] = 3;
  sU2ToCGNS[7] = 10;
  sU2ToCGNS[8] = 2;
  sU2ToCGNS[9] = 12;
  sU2ToCGNS[10] = 21;
  sU2ToCGNS[11] = 13;
  sU2ToCGNS[12] = 24;
  sU2ToCGNS[13] = 26;
  sU2ToCGNS[14] = 22;
  sU2ToCGNS[15] = 15;
  sU2ToCGNS[16] = 23;
  sU2ToCGNS[17] = 14;
  sU2ToCGNS[18] = 4;
  sU2ToCGNS[19] = 16;
  sU2ToCGNS[20] = 5;
  sU2ToCGNS[21] = 19;
  sU2ToCGNS[22] = 25;
  sU2ToCGNS[23] = 17;
  sU2ToCGNS[24] = 7;
  sU2ToCGNS[25] = 18;
  sU2ToCGNS[26] = 6;
}

void CCGNSElementType::CreateDataHEXA64(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                        vector<unsigned short>& sU2ToCGNS) {
  /* The HEXA_64 element is a cubic hexahedron. In CGNS the nodes are
     numbered as follows: - First the vertex nodes.
                          - Second the edge nodes.
                          - Third the face nodes.
                          - Fourth the volume nodes.
     In SU2 the node numbering takes place along increasing i-, j- and k-lines,
     where the i-direction is defined from node 0 to 1 and the j-direction
     from node 0 along the second edge and the k-direction from node 0 along
     the third edge. */
  vtkType = HEXAHEDRON;
  nPoly = 3;
  nDOFs = 64;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 8;
  sU2ToCGNS[2] = 9;
  sU2ToCGNS[3] = 1;
  sU2ToCGNS[4] = 15;
  sU2ToCGNS[5] = 32;
  sU2ToCGNS[6] = 33;
  sU2ToCGNS[7] = 10;
  sU2ToCGNS[8] = 14;
  sU2ToCGNS[9] = 35;
  sU2ToCGNS[10] = 34;
  sU2ToCGNS[11] = 11;
  sU2ToCGNS[12] = 3;
  sU2ToCGNS[13] = 13;
  sU2ToCGNS[14] = 12;
  sU2ToCGNS[15] = 2;
  sU2ToCGNS[16] = 16;
  sU2ToCGNS[17] = 36;
  sU2ToCGNS[18] = 37;
  sU2ToCGNS[19] = 18;
  sU2ToCGNS[20] = 49;
  sU2ToCGNS[21] = 56;
  sU2ToCGNS[22] = 57;
  sU2ToCGNS[23] = 40;
  sU2ToCGNS[24] = 48;
  sU2ToCGNS[25] = 59;
  sU2ToCGNS[26] = 58;
  sU2ToCGNS[27] = 41;
  sU2ToCGNS[28] = 22;
  sU2ToCGNS[29] = 45;
  sU2ToCGNS[30] = 44;
  sU2ToCGNS[31] = 20;
  sU2ToCGNS[32] = 17;
  sU2ToCGNS[33] = 39;
  sU2ToCGNS[34] = 38;
  sU2ToCGNS[35] = 19;
  sU2ToCGNS[36] = 50;
  sU2ToCGNS[37] = 60;
  sU2ToCGNS[38] = 61;
  sU2ToCGNS[39] = 43;
  sU2ToCGNS[40] = 51;
  sU2ToCGNS[41] = 63;
  sU2ToCGNS[42] = 62;
  sU2ToCGNS[43] = 42;
  sU2ToCGNS[44] = 23;
  sU2ToCGNS[45] = 46;
  sU2ToCGNS[46] = 47;
  sU2ToCGNS[47] = 21;
  sU2ToCGNS[48] = 4;
  sU2ToCGNS[49] = 24;
  sU2ToCGNS[50] = 25;
  sU2ToCGNS[51] = 5;
  sU2ToCGNS[52] = 31;
  sU2ToCGNS[53] = 52;
  sU2ToCGNS[54] = 53;
  sU2ToCGNS[55] = 26;
  sU2ToCGNS[56] = 30;
  sU2ToCGNS[57] = 55;
  sU2ToCGNS[58] = 54;
  sU2ToCGNS[59] = 27;
  sU2ToCGNS[60] = 7;
  sU2ToCGNS[61] = 29;
  sU2ToCGNS[62] = 28;
  sU2ToCGNS[63] = 6;
}

void CCGNSElementType::CreateDataHEXA125(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                                         vector<unsigned short>& sU2ToCGNS) {
  /* The HEXA_125 element is a quartic hexahedron. In CGNS the nodes are
     numbered as follows: - First the vertex nodes.
                          - Second the edge nodes.
                          - Third the face nodes.
                          - Fourth the volume nodes.
     In SU2 the node numbering takes place along increasing i-, j- and k-lines,
     where the i-direction is defined from node 0 to 1 and the j-direction
     from node 0 along the second edge and the k-direction from node 0 along
     the third edge. */
  vtkType = HEXAHEDRON;
  nPoly = 4;
  nDOFs = 125;

  sU2ToCGNS.resize(nDOFs);
  sU2ToCGNS[0] = 0;
  sU2ToCGNS[1] = 8;
  sU2ToCGNS[2] = 9;
  sU2ToCGNS[3] = 10;
  sU2ToCGNS[4] = 1;
  sU2ToCGNS[5] = 19;
  sU2ToCGNS[6] = 44;
  sU2ToCGNS[7] = 45;
  sU2ToCGNS[8] = 46;
  sU2ToCGNS[9] = 11;
  sU2ToCGNS[10] = 18;
  sU2ToCGNS[11] = 51;
  sU2ToCGNS[12] = 52;
  sU2ToCGNS[13] = 47;
  sU2ToCGNS[14] = 12;
  sU2ToCGNS[15] = 17;
  sU2ToCGNS[16] = 50;
  sU2ToCGNS[17] = 49;
  sU2ToCGNS[18] = 48;
  sU2ToCGNS[19] = 13;
  sU2ToCGNS[20] = 3;
  sU2ToCGNS[21] = 16;
  sU2ToCGNS[22] = 15;
  sU2ToCGNS[23] = 14;
  sU2ToCGNS[24] = 2;
  sU2ToCGNS[25] = 20;
  sU2ToCGNS[26] = 53;
  sU2ToCGNS[27] = 54;
  sU2ToCGNS[28] = 55;
  sU2ToCGNS[29] = 23;
  sU2ToCGNS[30] = 82;
  sU2ToCGNS[31] = 98;
  sU2ToCGNS[32] = 99;
  sU2ToCGNS[33] = 100;
  sU2ToCGNS[34] = 62;
  sU2ToCGNS[35] = 81;
  sU2ToCGNS[36] = 105;
  sU2ToCGNS[37] = 106;
  sU2ToCGNS[38] = 101;
  sU2ToCGNS[39] = 63;
  sU2ToCGNS[40] = 80;
  sU2ToCGNS[41] = 104;
  sU2ToCGNS[42] = 103;
  sU2ToCGNS[43] = 102;
  sU2ToCGNS[44] = 64;
  sU2ToCGNS[45] = 29;
  sU2ToCGNS[46] = 73;
  sU2ToCGNS[47] = 72;
  sU2ToCGNS[48] = 71;
  sU2ToCGNS[49] = 26;
  sU2ToCGNS[50] = 21;
  sU2ToCGNS[51] = 60;
  sU2ToCGNS[52] = 61;
  sU2ToCGNS[53] = 56;
  sU2ToCGNS[54] = 24;
  sU2ToCGNS[55] = 83;
  sU2ToCGNS[56] = 107;
  sU2ToCGNS[57] = 108;
  sU2ToCGNS[58] = 109;
  sU2ToCGNS[59] = 69;
  sU2ToCGNS[60] = 88;
  sU2ToCGNS[61] = 114;
  sU2ToCGNS[62] = 115;
  sU2ToCGNS[63] = 110;
  sU2ToCGNS[64] = 70;
  sU2ToCGNS[65] = 87;
  sU2ToCGNS[66] = 113;
  sU2ToCGNS[67] = 112;
  sU2ToCGNS[68] = 111;
  sU2ToCGNS[69] = 65;
  sU2ToCGNS[70] = 30;
  sU2ToCGNS[71] = 74;
  sU2ToCGNS[72] = 79;
  sU2ToCGNS[73] = 78;
  sU2ToCGNS[74] = 27;
  sU2ToCGNS[75] = 22;
  sU2ToCGNS[76] = 59;
  sU2ToCGNS[77] = 58;
  sU2ToCGNS[78] = 57;
  sU2ToCGNS[79] = 25;
  sU2ToCGNS[80] = 84;
  sU2ToCGNS[81] = 116;
  sU2ToCGNS[82] = 117;
  sU2ToCGNS[83] = 118;
  sU2ToCGNS[84] = 68;
  sU2ToCGNS[85] = 85;
  sU2ToCGNS[86] = 123;
  sU2ToCGNS[87] = 124;
  sU2ToCGNS[88] = 119;
  sU2ToCGNS[89] = 67;
  sU2ToCGNS[90] = 86;
  sU2ToCGNS[91] = 122;
  sU2ToCGNS[92] = 121;
  sU2ToCGNS[93] = 120;
  sU2ToCGNS[94] = 66;
  sU2ToCGNS[95] = 31;
  sU2ToCGNS[96] = 75;
  sU2ToCGNS[97] = 76;
  sU2ToCGNS[98] = 77;
  sU2ToCGNS[99] = 28;
  sU2ToCGNS[100] = 4;
  sU2ToCGNS[101] = 32;
  sU2ToCGNS[102] = 33;
  sU2ToCGNS[103] = 34;
  sU2ToCGNS[104] = 5;
  sU2ToCGNS[105] = 43;
  sU2ToCGNS[106] = 89;
  sU2ToCGNS[107] = 90;
  sU2ToCGNS[108] = 91;
  sU2ToCGNS[109] = 35;
  sU2ToCGNS[110] = 42;
  sU2ToCGNS[111] = 96;
  sU2ToCGNS[112] = 97;
  sU2ToCGNS[113] = 92;
  sU2ToCGNS[114] = 36;
  sU2ToCGNS[115] = 41;
  sU2ToCGNS[116] = 95;
  sU2ToCGNS[117] = 94;
  sU2ToCGNS[118] = 93;
  sU2ToCGNS[119] = 37;
  sU2ToCGNS[120] = 7;
  sU2ToCGNS[121] = 40;
  sU2ToCGNS[122] = 39;
  sU2ToCGNS[123] = 38;
  sU2ToCGNS[124] = 6;
}

#endif
