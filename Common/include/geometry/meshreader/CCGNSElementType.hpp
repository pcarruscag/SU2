/*!
 * \file CCGNSElementType.hpp
 * \brief Header file for the class CCGNSElementType.
 *        The implementations are in the <i>CCGNSElementType.cpp</i> file.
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

#pragma once

#include <vector>

#ifdef HAVE_CGNS
#include "cgnslib.h"
#endif

#ifdef HAVE_CGNS

using namespace std;

/*!
 * \class CCGNSElementType
 * \brief Class used to convert the CGNS format to SU2 format for high order elements.
 * \author: E. van der Weide
 */
class CCGNSElementType {
 private:
  vector<ElementType_t> cgnsTypeStored;            /*!< \brief CGNS element types for which the data is stored. */
  vector<unsigned short> vtkTypeStored;            /*!< \brief VTK type of the element. */
  vector<unsigned short> nPolyStored;              /*!< \brief Polynomial degree of the element. */
  vector<unsigned short> nDOFsStored;              /*!< \brief Number of DOFs of the element. */
  vector<vector<unsigned short> > sU2ToCGNSStored; /*!< \brief Double vector, which stores the conversion
                                                               from SU2 to CGNS for the type in local numbering. */
 public:
  /*--- Standard constructor, nothing to be done. ---*/
  CCGNSElementType() = default;

  /*--- Destructor, nothing to be done. ---*/
  ~CCGNSElementType() = default;

  /*!
   * \brief Converts the connectivity information from CGNS to SU2 format.
   * \param[in]  elemType  - CGNS elements type to be converted.
   * \param[in]  globalID  - Global ID of this element.
   * \param[in]  connCGNS      - Array with the connectivity of the element in CGNS format.
   * \param[out] connSU2       - Vector with the connectivity and meta data in SU2 format.
   */
  void CGNSToSU2(const ElementType_t elemType, const unsigned long globalID, const cgsize_t* connCGNS,
                 std::vector<unsigned long>& connSU2);

 private:
  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a node.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataNODE(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                      vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Bar2 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataBAR2(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                      vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Bar3 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataBAR3(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                      vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Bar4 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataBAR4(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                      vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Bar5 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataBAR5(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                      vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Tri3 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataTRI3(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                      vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Tri6 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataTRI6(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                      vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Tri10 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataTRI10(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                       vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Tri15 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataTRI15(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                       vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Quad4 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataQUAD4(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                       vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Quad9 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataQUAD9(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                       vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Quad16 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataQUAD16(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                        vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Quad25 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataQUAD25(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                        vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Tetra4 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataTETRA4(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                        vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Tetra10 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataTETRA10(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                         vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Tetra20 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataTETRA20(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                         vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Tetra35 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataTETRA35(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                         vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Pyra5 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataPYRA5(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                       vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Pyra14 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataPYRA14(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                        vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Pyra30 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataPYRA30(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                        vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Pyra55 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataPYRA55(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                        vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Penta6 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataPENTA6(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                        vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Penta18 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataPENTA18(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                         vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Penta40 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataPENTA40(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                         vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Penta75 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataPENTA75(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                         vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Hexa8 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataHEXA8(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                       vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Hexa27 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataHEXA27(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                        vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Hexa64 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataHEXA64(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                        vector<unsigned short>& sU2ToCGNS);

  /*!
   * \brief Converts the connectivity from CGNS to SU2 for a Hexa125 element.
   * \param[out] vtkType  - Corresponding VTK type
   * \param[out] nPoly     - Polynomial degree
   * \param[out] nDOFs     - Number of DOFs of the element.
   * \param[out] sU2ToCGNS - Vector containing the mapping from SU2 to CGNS.
   */
  void CreateDataHEXA125(unsigned short& vtkType, unsigned short& nPoly, unsigned short& nDOFs,
                         vector<unsigned short>& sU2ToCGNS);
};
#endif
