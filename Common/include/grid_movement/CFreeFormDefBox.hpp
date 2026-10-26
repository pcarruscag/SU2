/*!
 * \file CFreeFormDefBox.hpp
 * \brief Headers of the CFreeFormDefBox class.
 * \author F. Palacios & A. Galdran.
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

#include "CGridMovement.hpp"
#include "CFreeFormBlending.hpp"

/*!
 * \class CFreeFormDefBox
 * \brief Class for defining the free form FFDBox structure.
 * \author F. Palacios & A. Galdran.
 */
class CFreeFormDefBox : public CGridMovement {
 public:
  unsigned short nDim;                    /*!< \brief Number of dimensions of the problem. */
  unsigned short nCornerPoints,           /*!< \brief Number of corner points of the FFDBox. */
      nControlPoints, nControlPointsCopy; /*!< \brief Number of control points of the FFDBox. */
  su2double **coordCornerPoints,          /*!< \brief Coordinates of the corner points. */
      ****coordControlPoints,             /*!< \brief Coordinates of the control points. */
      ****parCoordControlPoints,          /*!< \brief Coordinates of the control points. */
      ****coordControlPointsCopy,         /*!< \brief Coordinates of the control points (copy). */
      ****coordSupportCP{nullptr};        /*!< \brief Coordinates of the support control points. */
  unsigned short lOrder, lOrderCopy,      /*!< \brief Order of the FFDBox in the i direction. */
      mOrder, mOrderCopy,                 /*!< \brief Order of the FFDBox in the j direction. */
      nOrder, nOrderCopy;                 /*!< \brief Order of the FFDBox in the k direction. */
  unsigned short lDegree, lDegreeCopy,    /*!< \brief Degree of the FFDBox in the i direction. (lOrder - 1)*/
      mDegree, mDegreeCopy,               /*!< \brief Degree of the FFDBox in the j direction. (mOrder - 1)*/
      nDegree, nDegreeCopy;               /*!< \brief Degree of the FFDBox in the k direction. (nOrder - 1)*/
  su2double *paramCoord, *paramCoordBuf,  /*!< \brief Parametric coordinates of a point. */
      *cartCoord, *cartCoordBuf;          /*!< \brief Cartesian coordinates of a point. */
  su2double objFunc;                      /*!< \brief Objective function of the point inversion process. */
  su2double* gradient;                    /*!< \brief Gradient of the point inversion process. */
  su2double** hessian;                    /*!< \brief Hessian of the point inversion process. */
  su2double maxCoord[3];                  /*!< \brief Maximum coordinates of the FFDBox. */
  su2double minCoord[3];                  /*!< \brief Minimum coordinates of the FFDBox. */
  string tag;                             /*!< \brief Tag to identify the FFDBox. */
  unsigned short level;                   /*!< \brief Nested level of the FFD box. */

  vector<su2double> cartesianCoord[3];  /*!< \brief Vector with all the cartesian coordinates in the FFD FFDBox. */
  vector<su2double> parametricCoord[3]; /*!< \brief Vector with all the parametrics coordinates in the FFD FFDBox. */
  vector<unsigned short> markerIndex;   /*!< \brief Vector with all markers in the FFD FFDBox. */
  vector<unsigned long> vertexIndex;    /*!< \brief Vector with all vertex index in the FFD FFDBox. */
  vector<unsigned long> pointIndex;     /*!< \brief Vector with all points index in the FFD FFDBox. */
  unsigned long nSurfacePoint;          /*!< \brief Number of surfaces in the FFD FFDBox. */
  vector<string> parentFFDBox;          /*!< \brief Vector with all the parent FFD FFDBox. */
  vector<string> childFFDBox;           /*!< \brief Vector with all the child FFD FFDBox. */
  vector<unsigned short> fixIPlane;     /*!< \brief Fix FFD I plane. */
  vector<unsigned short> fixJPlane;     /*!< \brief Fix FFD J plane. */
  vector<unsigned short> fixKPlane;     /*!< \brief Fix FFD K plane. */

  CFreeFormBlending** blendingFunction;

 public:
  /*!
   * \brief Constructor of the class.
   */
  CFreeFormDefBox(void);

  /*!
   * \overload
   * \param[in] val_lDegree - Degree of the FFDBox in the i direction.
   * \param[in] val_mDegree - Degree of the FFDBox in the j direction.
   * \param[in] val_nDegree - Degree of the FFDBox in the k direction.
   */
  CFreeFormDefBox(const unsigned short degree[], unsigned short bSplineOrder[], unsigned short kindBlending);

  /*!
   * \brief Destructor of the class.
   */
  ~CFreeFormDefBox(void) override;

  /*!
   * \brief Define the I planes to to fix in a FFD box.
   * \param[in] plane - Index of the plane to fix.
   */
  inline void SetFixIPlane(unsigned short plane) { fixIPlane.push_back(plane); }

  /*!
   * \brief Define the I planes to to fix in a FFD box.
   * \param[in] plane - Index of the plane to fix.
   */
  inline void SetFixJPlane(unsigned short plane) { fixJPlane.push_back(plane); }

  /*!
   * \brief Define the I planes to to fix in a FFD box.
   * \param[in] plane - Index of the plane to fix.
   */
  inline void SetFixKPlane(unsigned short plane) { fixKPlane.push_back(plane); }

  /*!
   * \brief Define the I planes to to fix in a FFD box.
   * \param[in] val_plane - Index of the plane to fix.
   */
  inline unsigned short GetFixIPlane(unsigned short index) { return fixIPlane[index]; }

  /*!
   * \brief Define the I planes to to fix in a FFD box.
   * \param[in] val_plane - Index of the plane to fix.
   */
  inline unsigned short GetFixJPlane(unsigned short index) { return fixJPlane[index]; }

  /*!
   * \brief Define the I planes to to fix in a FFD box.
   * \param[in] val_plane - Index of the plane to fix.
   */
  inline unsigned short GetFixKPlane(unsigned short index) { return fixKPlane[index]; }

  /*!
   * \brief Define the I planes to to fix in a FFD box.
   * \param[in] val_plane - Index of the plane to fix.
   */
  inline unsigned short GetNFixIPlane(void) const { return fixIPlane.size(); }

  /*!
   * \brief Define the I planes to to fix in a FFD box.
   * \param[in] val_plane - Index of the plane to fix.
   */
  inline unsigned short GetNFixJPlane(void) const { return fixJPlane.size(); }

  /*!
   * \brief Define the I planes to to fix in a FFD box.
   * \param[in] val_plane - Index of the plane to fix.
   */
  inline unsigned short GetNFixKPlane(void) const { return fixKPlane.size(); }

  /*!
   * \brief Add to the vector of markers a new marker.
   * \param[in] iMarker - New marker inside the FFD box.
   */
  inline void SetMarkerIndex(unsigned short iMarker) { markerIndex.push_back(iMarker); }

  /*!
   * \brief Add to the vector of vertices a new vertex.
   * \param[in] iVertex - New vertex inside the FFD box.
   */
  inline void SetVertexIndex(unsigned long iVertex) { vertexIndex.push_back(iVertex); }

  /*!
   * \brief Add to the vector of points a new point.
   * \param[in] iPoint - New point inside the FFD box.
   */
  inline void SetPointIndex(unsigned long iPoint) { pointIndex.push_back(iPoint); }

  /*!
   * \brief Add to the vector of cartesian coordinates a new coordinate.
   * \param[in] coord - New coordinate inside the FFD box.
   */
  inline void SetCartesianCoord(su2double* coord) {
    cartesianCoord[0].push_back(coord[0]);
    cartesianCoord[1].push_back(coord[1]);
    cartesianCoord[2].push_back(coord[2]);
  }

  /*!
   * \brief Adds to the vector of cartesian coordinates.
   * \param[in] coord - New coord inside FFD box.
   * \param[in] iSurfacePoints - Surface points of FFD box.
   */
  inline void SetCartesianCoord(const su2double* coord, unsigned long iSurfacePoints) {
    cartesianCoord[0][iSurfacePoints] = coord[0];
    cartesianCoord[1][iSurfacePoints] = coord[1];
    cartesianCoord[2][iSurfacePoints] = coord[2];
  }

  /*!
   * \brief Add to the vector of parametric coordinates a new coordinate.
   * \param[in] coord - New coordinate inside the FFD box.
   */
  inline void SetParametricCoord(su2double* coord) {
    parametricCoord[0].push_back(coord[0]);
    parametricCoord[1].push_back(coord[1]);
    parametricCoord[2].push_back(coord[2]);
  }

  /*!
   * \brief Add to the vector of parent FFDBoxes a new FFD FFDBox.
   * \param[in] iParentFFDBox - New parent FFDBox in the vector.
   */
  inline void SetParentFFDBox(string iParentFFDBox) { parentFFDBox.push_back(iParentFFDBox); }

  /*!
   * \brief Add to the vector of child FFDBoxes a new FFD FFDBox.
   * \param[in] iChildFFDBox - New child FFDBox in the vector.
   */
  inline void SetChildFFDBox(string iChildFFDBox) { childFFDBox.push_back(iChildFFDBox); }

  /*!
   * \brief Adds to the set of Parametric coordinates.
   * \param[in] coord - New coord inside FFD box.
   * \param[in] iSurfacePoints - Surface points of FFD box.
   */
  inline void SetParametricCoord(const su2double* coord, unsigned long iSurfacePoints) {
    parametricCoord[0][iSurfacePoints] = coord[0];
    parametricCoord[1][iSurfacePoints] = coord[1];
    parametricCoord[2][iSurfacePoints] = coord[2];
  }

  /*!
   * \brief Get index of the marker.
   * \param[in] iSurfacePoints - Surface points of FFD box.
   */
  inline unsigned short GetMarkerIndex(unsigned long iSurfacePoints) { return markerIndex[iSurfacePoints]; }

  /*!
   * \brief Get index of the marker.
   * \param[in] Get_VertexIndex - Surface points of FFD box.
   */
  inline unsigned long GetVertexIndex(unsigned long iSurfacePoints) { return vertexIndex[iSurfacePoints]; }

  /*!
   * \brief Get index of the point.
   * \param[in] Get_VertexIndex - Surface points of FFD box.
   */
  inline unsigned long GetPointIndex(unsigned long iSurfacePoints) { return pointIndex[iSurfacePoints]; }

  /*!
   * \brief Get Cartesian coordinates.
   * \param[in] Get_VertexIndex - Surface points of FFD box.
   */
  inline su2double* GetCartesianCoord(unsigned long iSurfacePoints) {
    cartCoordBuf[0] = cartesianCoord[0][iSurfacePoints];
    cartCoordBuf[1] = cartesianCoord[1][iSurfacePoints];
    cartCoordBuf[2] = cartesianCoord[2][iSurfacePoints];
    return cartCoordBuf;
  }

  /*!
   * \brief Get parametric coordinates.
   * \param[in] Get_VertexIndex - Surface points of FFD box.
   */
  inline su2double* GetParametricCoord(unsigned long iSurfacePoints) {
    paramCoordBuf[0] = parametricCoord[0][iSurfacePoints];
    paramCoordBuf[1] = parametricCoord[1][iSurfacePoints];
    paramCoordBuf[2] = parametricCoord[2][iSurfacePoints];
    return paramCoordBuf;
  }

  /*!
   * \brief Get number of surface points.
   */
  inline unsigned long GetnSurfacePoint(void) const { return pointIndex.size(); }

  /*!
   * \brief Get number of parent FFD boxes.
   */
  inline unsigned short GetnParentFFDBox(void) const { return parentFFDBox.size(); }

  /*!
   * \brief Get number of child FFD boxes.
   */
  inline unsigned short GetnChildFFDBox(void) const { return childFFDBox.size(); }

  /*!
   * \brief Get tag of parent FFD box.
   * \param[in] valParentFFDBox - idex of parent FFD box.
   */
  inline string GetParentFFDBoxTag(unsigned short valParentFFDBox) { return parentFFDBox[valParentFFDBox]; }

  /*!
   * \brief Get tag of child FFD box.
   * \param[in] valChildFFDBox - index of child FFD box.
   */
  inline string GetChildFFDBoxTag(unsigned short valChildFFDBox) { return childFFDBox[valChildFFDBox]; }

  /*!
   * \brief Change the the position of the corners of the unitary FFDBox,
   *        and find the position of the control points for the FFDBox
   * \param[in] ffdBox - Original FFDBox where we want to compute the control points.
   */
  void SetSupportCPChange(CFreeFormDefBox* ffdBox);

  /*!
   * \brief Set the number of corner points.
   * \param[in] ncornerpoints - Number of corner points.
   */
  inline void SetnCornerPoints(unsigned short ncornerpoints) { nCornerPoints = ncornerpoints; }

  /*!
   * \brief Get the number of corner points.
   * \return Number of corner points.
   */
  inline unsigned short GetnCornerPoints(void) const { return nCornerPoints; }

  /*!
   * \brief Get the number of control points.
   * \return Number of control points.
   */
  inline unsigned short GetnControlPoints(void) const { return nControlPoints; }

  /*!
   * \brief Get the number of control points.
   * \return Number of control points.
   */
  inline void SetnControlPoints(void) { nControlPoints = lOrder * mOrder * nOrder; }

  /*!
   * \brief Get the number of numerical points on the surface.
   * \return Number of numerical points on the surface.
   */
  inline unsigned long GetnSurfacePoints(void) { return 0; }

  /*!
   * \brief Set the corner point for the unitary FFDBox.
   */
  void SetUnitCornerPoints(void);

  /*!
   * \brief Set the coordinates of the corner points.
   * \param[in] coord - Coordinates of the corner point with index <i>val_icornerpoints</i>.
   * \param[in] icornerpoints - Index of the corner point.
   */
  inline void SetCoordCornerPoints(const su2double* coord, unsigned short icornerpoints) {
    for (unsigned short iDim = 0; iDim < nDim; iDim++) coordCornerPoints[icornerpoints][iDim] = coord[iDim];
  }

  /*!
   * \overload
   * \param[in] xcoord - X coordinate of the corner point with index <i>val_icornerpoints</i>.
   * \param[in] ycoord - Y coordinate of the corner point with index <i>val_icornerpoints</i>.
   * \param[in] zcoord - Z coordinate of the corner point with index <i>val_icornerpoints</i>.
   * \param[in] icornerpoints - Index of the corner point.
   */
  inline void SetCoordCornerPoints(su2double xcoord, su2double ycoord, su2double zcoord, unsigned short icornerpoints) {
    coordCornerPoints[icornerpoints][0] = xcoord;
    coordCornerPoints[icornerpoints][1] = ycoord;
    coordCornerPoints[icornerpoints][2] = zcoord;
  }

  /*!
   * \brief Set the coordinates of the control points.
   * \param[in] coord - Coordinates of the control point.
   * \param[in] iDegree - Index of the FFDBox, i direction.
   * \param[in] jDegree - Index of the FFDBox, j direction.
   * \param[in] kDegree - Index of the FFDBox, k direction.
   */
  inline void SetCoordControlPoints(const su2double* coord, unsigned short iDegree, unsigned short jDegree,
                                    unsigned short kDegree) {
    for (unsigned short iDim = 0; iDim < nDim; iDim++) {
      coordControlPoints[iDegree][jDegree][kDegree][iDim] = coord[iDim];
    }
  }

  /*!
   * \brief Set the coordinates of the control points.
   * \param[in] coord - Coordinates of the control point.
   * \param[in] iDegree - Index of the FFDBox, i direction.
   * \param[in] jDegree - Index of the FFDBox, j direction.
   * \param[in] kDegree - Index of the FFDBox, k direction.
   */
  inline void SetCoordControlPointsCopy(const su2double* coord, unsigned short iDegree, unsigned short jDegree,
                                        unsigned short kDegree) {
    for (unsigned short iDim = 0; iDim < nDim; iDim++) {
      coordControlPointsCopy[iDegree][jDegree][kDegree][iDim] = coord[iDim];
    }
  }

  /*!
   * \brief Set the coordinates of the control points.
   * \param[in] coord - Coordinates of the control point.
   * \param[in] iDegree - Index of the FFDBox, i direction.
   * \param[in] jDegree - Index of the FFDBox, j direction.
   * \param[in] kDegree - Index of the FFDBox, k direction.
   */
  inline void SetParCoordControlPoints(const su2double* coord, unsigned short iDegree, unsigned short jDegree,
                                       unsigned short kDegree) {
    for (unsigned short iDim = 0; iDim < nDim; iDim++)
      parCoordControlPoints[iDegree][jDegree][kDegree][iDim] = coord[iDim];
  }

  /*!
   * \brief Get the coordinates of the corner points.
   * \param[in] dim - Index of the coordinate (x, y, z).
   * \param[in] icornerpoints - Index of the corner point.
   * \return Coordinate <i>val_dim</i> of the corner point <i>val_icornerpoints</i>.
   */
  inline su2double GetCoordCornerPoints(unsigned short dim, unsigned short icornerpoints) const {
    return coordCornerPoints[icornerpoints][dim];
  }

  /*!
   * \brief Get the coordinates of the corner points.
   * \param[in] icornerpoints - Index of the corner point.
   * \return Pointer to the coordinate vector of the corner point <i>val_icornerpoints</i>.
   */
  inline su2double* GetCoordCornerPoints(unsigned short icornerpoints) const {
    return coordCornerPoints[icornerpoints];
  }

  /*!
   * \brief Get the coordinates of the control point.
   * \param[in] iindex - Value of the local i index of the control point.
   * \param[in] jindex - Value of the local j index of the control point.
   * \param[in] kindex - Value of the local k index of the control point.
   * \return Pointer to the coordinate vector of the control point with local index (i, j, k).
   */
  inline su2double* GetCoordControlPoints(unsigned short iindex, unsigned short jindex, unsigned short kindex) const {
    return coordControlPoints[iindex][jindex][kindex];
  }

  /*!
   * \brief Get the parametric coordinates of the control point.
   * \param[in] iindex - Value of the local i index of the control point.
   * \param[in] jindex - Value of the local j index of the control point.
   * \param[in] kindex - Value of the local k index of the control point.
   * \return Pointer to the coordinate vector of the control point with local index (i, j, k).
   */
  inline su2double* GetParCoordControlPoints(unsigned short iindex, unsigned short jindex,
                                             unsigned short kindex) const {
    return parCoordControlPoints[iindex][jindex][kindex];
  }

  /*!
   * \brief Set the control points in a parallelepiped (hexahedron).
   */
  void SetControlPointsParallelepiped(void);

  /*!
   * \brief Set the control points of the final chuck in a unitary hexahedron free form.
   * \param[in] ffdBox - Original FFDBox where we want to compute the control points.
   */
  void SetSupportCP(CFreeFormDefBox* ffdBox);

  /*!
   * \brief Set the new value of the coordinates of the control points.
   * \param[in] index - Local index (i, j, k) of the control point.
   * \param[in] movement - Movement of the control point.
   */
  inline void SetControlPoints(const unsigned short* index, const su2double* movement) {
    for (unsigned short iDim = 0; iDim < nDim; iDim++)
      coordControlPoints[index[0]][index[1]][index[2]][iDim] += movement[iDim];
  }

  /*!
   * \brief Set the original value of the control points.
   */
  inline void SetOriginalControlPoints() {
    for (unsigned short iDegree = 0; iDegree <= lDegreeCopy; iDegree++)
      for (unsigned short jDegree = 0; jDegree <= mDegreeCopy; jDegree++)
        for (unsigned short kDegree = 0; kDegree <= nDegreeCopy; kDegree++)
          for (unsigned short iDim = 0; iDim < nDim; iDim++)
            coordControlPoints[iDegree][jDegree][kDegree][iDim] =
                coordControlPointsCopy[iDegree][jDegree][kDegree][iDim];

    lDegree = lDegreeCopy;
    mDegree = mDegreeCopy;
    nDegree = nDegreeCopy;
    lOrder = lOrderCopy;
    mOrder = mOrderCopy;
    nOrder = nOrderCopy;
    nControlPoints = nControlPointsCopy;
  }

  /*!
   * \brief Set the tecplot file of the FFD chuck structure.
   * \param[in] iFFDBox - Index of the FFD box.
   * \param[in] original - Original box (before deformation).
   */
  void SetTecplot(CGeometry* geometry, unsigned short iFFDBox, bool original);

  /*!
   * \brief Set the paraview file of the FFD chuck structure.
   * \param[in] iFFDBox - Index of the FFD box.
   * \param[in] original - Original box (before deformation).
   */
  void SetParaview(CGeometry* geometry, unsigned short iFFDBox, bool original);

  /*!
   * \brief Set the CGNS file of the FFD chuck structure.
   * \param[in] iFFDBox - Index of the FFD box.
   * \param[in] original - Original box (before deformation).
   */
  void SetCGNS(CGeometry* geometry, unsigned short iFFDBox, bool original);

  /*!
   * \brief Set Cylindrical to Cartesians_ControlPoints.
   * \param[in] config - Definition of the particular problem.
   */
  void SetCyl2CartControlPoints(CConfig* config);

  /*!
   * \brief Set Cartesians to Cylindrical ControlPoints.
   * \param[in] config - Definition of the particular problem.
   */
  void SetCart2CylControlPoints(CConfig* config);

  /*!
   * \brief Set Cylindrical to Cartesians_CornerPoints.
   * \param[in] config - Definition of the particular problem.
   */
  void SetCyl2CartCornerPoints(CConfig* config);

  /*!
   * \brief Set Cartesians to Cylindrical CornerPoints.
   * \param[in] config - Definition of the particular problem.
   */
  void SetCart2CylCornerPoints(CConfig* config);

  /*!
   * \brief Set Spherical to Cartesians ControlPoints.
   * \param[in] config - Definition of the particular problem.
   */
  void SetSphe2CartControlPoints(CConfig* config);

  /*!
   * \brief SetCartesians to Spherical ControlPoints.
   * \param[in] config - Definition of the particular problem.
   */
  void SetCart2SpheControlPoints(CConfig* config);

  /*!
   * \brief Set Spherical to Cartesians_CornerPoints.
   * \param[in] config - Definition of the particular problem.
   */
  void SetSphe2CartCornerPoints(CConfig* config);

  /*!
   * \brief Set Cartesians to Spherical Corner Points.
   * \param[in] config - Definition of the particular problem.
   */
  void SetCart2SpheCornerPoints(CConfig* config);

  /*!
   * \brief Set the cartesian coords of a point in R^3 and convert them to the parametric coords of
   *        our parametrization of a paralellepiped.
   * \param[in] cartCoord - Cartesian coordinates of a point.
   * \return Pointer to the parametric coordinates of a point.
   */
  su2double* GetParametricCoordAnalytical(const su2double* cartCoord);

  /*!
   * \brief Iterative strategy for computing the parametric coordinates.
   * \param[in] xyz - Cartesians coordinates of the target point.
   * \param[in] guess - Initial guess for doing the parametric coordinates search.
   * \param[in] tol - Level of convergence of the iterative method.
   * \param[in] it_max - Maximal number of iterations.
   * \return Parametric coordinates of the point.
   */
  su2double* GetParametricCoordIterative(unsigned long iPoint, su2double* xyz, const su2double* guess, CConfig* config);

  /*!
   * \brief Compute the cross product.
   * \param[in] v1 - First input vector.
   * \param[in] v2 - Second input vector.
   * \param[out] v3 - Output vector wuth the cross product.
   */
  inline void CrossProduct(const su2double* v1, const su2double* v2, su2double* v3) {
    v3[0] = v1[1] * v2[2] - v1[2] * v2[1];
    v3[1] = v1[2] * v2[0] - v1[0] * v2[2];
    v3[2] = v1[0] * v2[1] - v1[1] * v2[0];
  }

  /*!
   * \brief Compute the doc product.
   * \param[in] v1 - First input vector.
   * \param[in] v2 - Sencond input vector.
   * \return Dot product between <i>v1</i>, and <i>v2</i>.
   */
  inline su2double DotProduct(const su2double* v1, const su2double* v2) {
    su2double scalar = v1[0] * v2[0] + v1[1] * v2[1] + v1[2] * v2[2];
    return scalar;
  }

  /*!
   * \brief Here we take the parametric coords of a point in the box and we convert them to the
   *        physical cartesian coords by plugging the ParamCoords on the Bezier parameterization of our box.
   * \param[in] paramCoord - Parametric coordinates of a point.
   * \return Pointer to the cartesian coordinates of a point.
   */
  su2double* EvalCartesianCoord(su2double* paramCoord) const;

  /*!
   * \brief Get the order in the l direction of the FFD FFDBox.
   * \return Order in the l direction of the FFD FFDBox.
   */
  inline unsigned short GetlOrder(void) const { return lOrder; }

  /*!
   * \brief Get the order in the m direction of the FFD FFDBox.
   * \return Order in the m direction of the FFD FFDBox.
   */
  inline unsigned short GetmOrder(void) const { return mOrder; }

  /*!
   * \brief Get the order in the n direction of the FFD FFDBox.
   * \return Order in the n direction of the FFD FFDBox.
   */
  inline unsigned short GetnOrder(void) const { return nOrder; }

  /*!
   * \brief Get the order in the l direction of the FFD FFDBox.
   * \return Order in the l direction of the FFD FFDBox.
   */
  inline void SetlOrder(unsigned short valLOrder) {
    lOrder = valLOrder;
    lDegree = lOrder - 1;
  }

  /*!
   * \brief Get the order in the m direction of the FFD FFDBox.
   * \return Order in the m direction of the FFD FFDBox.
   */
  inline void SetmOrder(unsigned short valMOrder) {
    mOrder = valMOrder;
    mDegree = mOrder - 1;
  }

  /*!
   * \brief Get the order in the n direction of the FFD FFDBox.
   * \return Order in the n direction of the FFD FFDBox.
   */
  inline void SetnOrder(unsigned short valNOrder) {
    nOrder = valNOrder;
    nDegree = nOrder - 1;
  }

  /*!
   * \brief Returns true if the point is inside the FFD.
   * \param[in] coord - Coordinate of the point to check.
   */
  bool CheckPointInsideFFD(const su2double* coord) const;

  /*!
   * \brief Set the zone of the computational domain that is going to be deformed.
   * \param[in] geometry - Geometrical definition of the problem.
   * \param[in] config - Definition of the particular problem.
   * \param[in] iFFDBox - Index of the FFDBox.
   */
  // this routine is not used. We should consider deleting it.
  void SetDeformationZone(CGeometry* geometry, CConfig* config, unsigned short iFFDBox) const;

  /*!
   * \brief The routine computes the gradient of F(u, v, w) = ||X(u, v, w)-(x, y, z)||^2  evaluated at (u, v, w).
   * \param[in] coord - Parametric coordiates of the target point.
   * \param[in] xyz - Cartesians coordinates of the point.
   * \param[in] analytical - Compute the analytical gradient.
   * \return Value of the analytical gradient.
   */
  su2double* GetFFDGradient(su2double* coord, su2double* xyz);

  /*!
   * \brief The routine that computes the Hessian of F(u, v, w) = ||X(u, v, w)-(x, y, z)||^2 evaluated at (u, v, w)
   *        Input: (u, v, w), (x, y, z)
   *        Output: Hessian F (u, v, w).
   * \param[in] uvw - Current value of the parametrics coordinates.
   * \param[in] xyz - Cartesians coordinates of the target point to compose the functional.
   * \param[in] valHessian - Value of the hessian.
   */
  void GetFFDHessian(su2double* uvw, su2double* xyz, su2double** valHessian);

  /*!
   * \brief An auxiliary routine to help us compute the gradient of F(u, v, w) = ||X(u, v, w)-(x, y, z)||^2 =
   *        (Sum_ijk^lmn P1_ijk Bi Bj Bk -x)^2+(Sum_ijk^lmn P2_ijk Bi Bj Bk -y)^2+(Sum_ijk^lmn P3_ijk Bi Bj Bk -z)^2
   *        Input: val_t, val_diff (to identify the index of the Bernstein polynomail we differentiate), the i, j, k ,
   * l, m, n E.G.: val_diff=2 => we differentiate w.r.t. w  (val_diff=0,1, or 2) Output: d [B_i^l*B_j^m *B_k^n] / d
   * val_diff (val_u, val_v, val_w). \param[in] uvw - __________. \param[in] diff - __________. \param[in] ijk -
   * __________. \param[in] lmn - Degree of the FFD box. \return __________.
   */
  su2double GetDerivative1(su2double* uvw, unsigned short diff, unsigned short* ijk, unsigned short* lmn) const;

  /*!
   * \brief An auxiliary routine to help us compute the gradient of F(u, v, w) = ||X(u, v, w)-(x, y, z)||^2 =
   *        (Sum_ijk^lmn P1_ijk Bi Bj Bk -x)^2+(Sum_ijk^lmn P2_ijk Bi Bj Bk -y)^2+(Sum_ijk^lmn P3_ijk Bi Bj Bk -z)^2
   *        Input: (u, v, w), dim , xyz=(x, y, z), l, m, n E.G.: dim=2 => we use the third coordinate of the control
   * points, and the z-coordinate of xyz  (0<=dim<=2) Output: 2* ( (Sum_{i, j, k}^l, m, n P_{ijk}[dim] B_i^l[u] B_j^m[v]
   * B_k^n[w]) - xyz[dim]). \param[in] uvw - __________. \param[in] dim - __________. \param[in] xyz - __________.
   * \param[in] lmn - Degree of the FFD box.
   * \return __________.
   */
  su2double GetDerivative2(su2double* uvw, unsigned short dim, const su2double* xyz, const unsigned short* lmn) const;

  /*!
   * \brief An auxiliary routine to help us compute the gradient of F(u, v, w) = ||X(u, v, w)-(x, y, z)||^2 =
   *        (Sum_ijk^lmn P1_ijk Bi Bj Bk -x)^2+(Sum_ijk^lmn P2_ijk Bi Bj Bk -y)+(Sum_ijk^lmn P3_ijk Bi Bj Bk -z)
   * \param[in] uvw - Parametric coordiates of the point.
   * \param[in] dim - Value of the coordinate to be differentiate.
   * \param[in] diffThis - Diferentiation with respect this coordinate.
   * \param[in] lmn - Degree of the FFD box.
   * \return Sum_{i, j, k}^{l, m, n} [one of them with -1,
   *        depending on diff_this=0,1 or 2] P_{ijk}[dim] * (B_i^l[u] B_j^m[v] B_k^n[w])--one of them diffrentiated;
   *        which? diff_thiss will tell us ; E.G.: dim=2, diff_this=1 => we use the third coordinate of the control
   *        points, and derivate de v-Bersntein polynomial (use m-1 when summing!!).
   */
  su2double GetDerivative3(su2double* uvw, unsigned short dim, unsigned short diffThis, unsigned short* lmn) const;

  /*!
   * \brief An auxiliary routine to help us compute the Hessian of F(u, v, w) = ||X(u, v, w)-(x, y, z)||^2 =
   *        (Sum_ijk^lmn P1_ijk Bi Bj Bk -x)^2+(Sum_ijk^lmn P2_ijk Bi Bj Bk -y)+(Sum_ijk^lmn P3_ijk Bi Bj Bk -z)
   *        Input: val_t, val_diff, val_diff2 (to identify the index of the Bernstein polynomials we differentiate), the
   * i, j, k , l, m, n E.G.: val_diff=1, val_diff2=2  =>  we differentiate w.r.t. v and w  (val_diff=0,1, or 2) E.G.:
   * val_diff=0, val_diff2=0 => we differentiate w.r.t. u two times Output: [d [B_i^l*B_j^m *B_k^n]/d val_diff *d
   * [B_i^l*B_j^m *B_k^n]/d val_diff2] (val_u, val_v, val_w) . \param[in] uvw - __________. \param[in] diff -
   * __________. \param[in] diff2 - __________. \param[in] ijk - __________. \param[in] lmn - Degree of the FFD box.
   * \return __________.
   */
  su2double GetDerivative4(su2double* uvw, unsigned short diff, unsigned short diff2, unsigned short* ijk,
                           unsigned short* lmn) const;

  /*!
   * \brief An auxiliary routine to help us compute the Hessian of F(u, v, w) = ||X(u, v, w)-(x, y, z)||^2 =
   *        (Sum_ijk^lmn P1_ijk Bi Bj Bk -x)^2+(Sum_ijk^lmn P2_ijk Bi Bj Bk -y)+(Sum_ijk^lmn P3_ijk Bi Bj Bk -z)
   *        Input: (u, v, w), dim , diff_this, diff_this_also, xyz=(x, y, z), l, m, n
   *        Output:
   *        Sum_{i, j, k}^{l, m, n} [two of them with -1, depending on diff_this, diff_this_also=0,1 or 2]
   *        P_{ijk}[dim] * (B_i^l[u] B_j^m[v] B_k^n[w])--one of them diffrentiated; which? diff_thiss will tell us ;
   *        E.G.: dim=2, diff_this=1 => we use the third coordinate of the control points, and derivate de v-Bersntein
   *        polynomial (use m-1 when summing!!).
   * \param[in] uvw - __________.
   * \param[in] dim - __________.
   * \param[in] diffThis - __________.
   * \param[in] diffThisAlso - __________.
   * \param[in] lmn - Degree of the FFD box.
   * \return __________.
   */
  su2double GetDerivative5(su2double* uvw, unsigned short dim, unsigned short diffThis, unsigned short diffThisAlso,
                           unsigned short* lmn) const;

  /*!
   * \brief Euclidean norm of a vector.
   * \param[in] a - _______.
   * \return __________.
   */
  inline su2double GetNorm(const su2double* a) {
    su2double norm = sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
    return norm;
  }

  /*!
   * \brief Set the tag that identify a FFDBox.
   * \param[in] valTag - value of the tag.
   */
  inline void SetTag(string valTag) { tag = valTag; }

  /*!
   * \brief Get the tag that identify a FFDBox.
   * \return Value of the tag that identigy the FFDBox.
   */
  inline string GetTag() const { return tag; }

  /*!
   * \brief Set the nested level of the FFDBox.
   * \param[in] valLevel - value of the level.
   */
  inline void SetLevel(unsigned short valLevel) { level = valLevel; }

  /*!
   * \brief Get the nested level of the FFDBox.
   * \return Value of the nested level of the the FFDBox.
   */
  inline unsigned short GetLevel() const { return level; }
};
