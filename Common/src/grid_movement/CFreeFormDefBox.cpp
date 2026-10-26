/*!
 * \file CFreeFormDefBox.cpp
 * \brief Subroutines for handling Free-Form Deformation Boxes
 * \author F. Palacios, T. Economon, S. Padron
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

#include "../../include/grid_movement/CFreeFormDefBox.hpp"
#include "../../include/grid_movement/CBezierBlending.hpp"
#include "../../include/grid_movement/CBSplineBlending.hpp"
#include "../../include/toolboxes/geometry_toolbox.hpp"

CFreeFormDefBox::CFreeFormDefBox() : CGridMovement() {}

CFreeFormDefBox::CFreeFormDefBox(const unsigned short degree[], unsigned short bSplineOrder[],
                                 unsigned short kindBlending)
    : CGridMovement() {
  unsigned short iCornerPoints, iOrder, jOrder, kOrder, iDim;

  /*--- FFD is always 3D (even in 2D problems) ---*/

  nDim = 3;
  nCornerPoints = 8;

  /*--- Allocate Corners points ---*/

  coordCornerPoints = new su2double*[nCornerPoints];
  for (iCornerPoints = 0; iCornerPoints < nCornerPoints; iCornerPoints++)
    coordCornerPoints[iCornerPoints] = new su2double[nDim];

  paramCoord = new su2double[nDim];
  paramCoordBuf = new su2double[nDim];
  cartCoord = new su2double[nDim];
  cartCoordBuf = new su2double[nDim];
  gradient = new su2double[nDim];

  lDegree = degree[0];
  lOrder = lDegree + 1;
  mDegree = degree[1];
  mOrder = mDegree + 1;
  nDegree = degree[2];
  nOrder = nDegree + 1;
  nControlPoints = lOrder * mOrder * nOrder;

  lDegreeCopy = degree[0];
  lOrderCopy = lDegree + 1;
  mDegreeCopy = degree[1];
  mOrderCopy = mDegree + 1;
  nDegreeCopy = degree[2];
  nOrderCopy = nDegree + 1;
  nControlPointsCopy = lOrderCopy * mOrderCopy * nOrderCopy;

  coordControlPoints = new su2double***[lOrder];
  parCoordControlPoints = new su2double***[lOrder];
  coordControlPointsCopy = new su2double***[lOrder];
  for (iOrder = 0; iOrder < lOrder; iOrder++) {
    coordControlPoints[iOrder] = new su2double**[mOrder];
    parCoordControlPoints[iOrder] = new su2double**[mOrder];
    coordControlPointsCopy[iOrder] = new su2double**[mOrder];
    for (jOrder = 0; jOrder < mOrder; jOrder++) {
      coordControlPoints[iOrder][jOrder] = new su2double*[nOrder];
      parCoordControlPoints[iOrder][jOrder] = new su2double*[nOrder];
      coordControlPointsCopy[iOrder][jOrder] = new su2double*[nOrder];
      for (kOrder = 0; kOrder < nOrder; kOrder++) {
        coordControlPoints[iOrder][jOrder][kOrder] = new su2double[nDim];
        parCoordControlPoints[iOrder][jOrder][kOrder] = new su2double[nDim];
        coordControlPointsCopy[iOrder][jOrder][kOrder] = new su2double[nDim];
        for (iDim = 0; iDim < nDim; iDim++) {
          coordControlPoints[iOrder][jOrder][kOrder][iDim] = 0.0;
          parCoordControlPoints[iOrder][jOrder][kOrder][iDim] = 0.0;
          coordControlPointsCopy[iOrder][jOrder][kOrder][iDim] = 0.0;
        }
      }
    }
  }

  blendingFunction = new CFreeFormBlending*[nDim];

  if (kindBlending == BEZIER) {
    blendingFunction[0] = new CBezierBlending(lOrder, lOrder);
    blendingFunction[1] = new CBezierBlending(mOrder, mOrder);
    blendingFunction[2] = new CBezierBlending(nOrder, nOrder);
  }
  if (kindBlending == BSPLINE_UNIFORM) {
    blendingFunction[0] = new CBSplineBlending(bSplineOrder[0], lOrder);
    blendingFunction[1] = new CBSplineBlending(bSplineOrder[1], mOrder);
    blendingFunction[2] = new CBSplineBlending(bSplineOrder[2], nOrder);
  }
}

CFreeFormDefBox::~CFreeFormDefBox() {
  unsigned short iOrder, jOrder, kOrder, iCornerPoints, iDim;

  for (iOrder = 0; iOrder < lOrder; iOrder++) {
    for (jOrder = 0; jOrder < mOrder; jOrder++) {
      for (kOrder = 0; kOrder < nOrder; kOrder++) {
        delete[] coordControlPoints[iOrder][jOrder][kOrder];
        delete[] parCoordControlPoints[iOrder][jOrder][kOrder];
        delete[] coordControlPointsCopy[iOrder][jOrder][kOrder];
        if (coordSupportCP != nullptr) delete[] coordSupportCP[iOrder][jOrder][kOrder];
      }
      delete[] coordControlPoints[iOrder][jOrder];
      delete[] parCoordControlPoints[iOrder][jOrder];
      delete[] coordControlPointsCopy[iOrder][jOrder];
      if (coordSupportCP != nullptr) delete[] coordSupportCP[iOrder][jOrder];
    }
    delete[] coordControlPoints[iOrder];
    delete[] parCoordControlPoints[iOrder];
    delete[] coordControlPointsCopy[iOrder];
    if (coordSupportCP != nullptr) delete[] coordSupportCP[iOrder];
  }

  delete[] coordControlPoints;
  delete[] parCoordControlPoints;
  delete[] coordControlPointsCopy;
  delete[] coordSupportCP;

  delete[] paramCoord;
  delete[] paramCoordBuf;
  delete[] cartCoord;
  delete[] cartCoordBuf;
  delete[] gradient;

  for (iCornerPoints = 0; iCornerPoints < nCornerPoints; iCornerPoints++) delete[] coordCornerPoints[iCornerPoints];
  delete[] coordCornerPoints;

  /*--- nDim is 3 at allocation but might change later, so we used fixed 3 as upper bound for deallocation ---*/
  for (iDim = 0; iDim < 3; iDim++) {
    delete blendingFunction[iDim];
  }
  delete[] blendingFunction;
}

void CFreeFormDefBox::SetUnitCornerPoints() {
  unsigned short iDim;
  auto* coord = new su2double[nDim];

  for (iDim = 0; iDim < nDim; iDim++) coord[iDim] = 0.0;

  coord[0] = 0.0;
  coord[1] = 0.0;
  coord[2] = 0.0;
  this->SetCoordCornerPoints(coord, 0);
  coord[0] = 1.0;
  coord[1] = 0.0;
  coord[2] = 0.0;
  this->SetCoordCornerPoints(coord, 1);
  coord[0] = 1.0;
  coord[1] = 1.0;
  coord[2] = 0.0;
  this->SetCoordCornerPoints(coord, 2);
  coord[0] = 0.0;
  coord[1] = 1.0;
  coord[2] = 0.0;
  this->SetCoordCornerPoints(coord, 3);
  coord[0] = 0.0;
  coord[1] = 0.0;
  coord[2] = 1.0;
  this->SetCoordCornerPoints(coord, 4);
  coord[0] = 1.0;
  coord[1] = 0.0;
  coord[2] = 1.0;
  this->SetCoordCornerPoints(coord, 5);
  coord[0] = 1.0;
  coord[1] = 1.0;
  coord[2] = 1.0;
  this->SetCoordCornerPoints(coord, 6);
  coord[0] = 0.0;
  coord[1] = 1.0;
  coord[2] = 1.0;
  this->SetCoordCornerPoints(coord, 7);

  delete[] coord;
}

void CFreeFormDefBox::SetControlPointsParallelepiped() {
  unsigned short iDim, iDegree, jDegree, kDegree;

  /*--- Set base control points according to the notation of Vtk for hexahedrons ---*/
  for (iDim = 0; iDim < nDim; iDim++) {
    coordControlPoints[0][0][0][iDim] = coordCornerPoints[0][iDim];
    coordControlPoints[lOrder - 1][0][0][iDim] = coordCornerPoints[1][iDim];
    coordControlPoints[lOrder - 1][mOrder - 1][0][iDim] = coordCornerPoints[2][iDim];
    coordControlPoints[0][mOrder - 1][0][iDim] = coordCornerPoints[3][iDim];
    coordControlPoints[0][0][nOrder - 1][iDim] = coordCornerPoints[4][iDim];
    coordControlPoints[lOrder - 1][0][nOrder - 1][iDim] = coordCornerPoints[5][iDim];
    coordControlPoints[lOrder - 1][mOrder - 1][nOrder - 1][iDim] = coordCornerPoints[6][iDim];
    coordControlPoints[0][mOrder - 1][nOrder - 1][iDim] = coordCornerPoints[7][iDim];
  }

  /*--- Fill the rest of the cubic matrix of control points with uniform spacing (parallelepiped) ---*/
  for (iDegree = 0; iDegree <= lDegree; iDegree++)
    for (jDegree = 0; jDegree <= mDegree; jDegree++)
      for (kDegree = 0; kDegree <= nDegree; kDegree++) {
        coordControlPoints[iDegree][jDegree][kDegree][0] =
            coordCornerPoints[0][0] +
            su2double(iDegree) / su2double(lDegree) * (coordCornerPoints[1][0] - coordCornerPoints[0][0]);
        coordControlPoints[iDegree][jDegree][kDegree][1] =
            coordCornerPoints[0][1] +
            su2double(jDegree) / su2double(mDegree) * (coordCornerPoints[3][1] - coordCornerPoints[0][1]);
        coordControlPoints[iDegree][jDegree][kDegree][2] =
            coordCornerPoints[0][2] +
            su2double(kDegree) / su2double(nDegree) * (coordCornerPoints[4][2] - coordCornerPoints[0][2]);
      }
}

void CFreeFormDefBox::SetSupportCP(CFreeFormDefBox* ffdBox) {
  unsigned short iDim, iOrder, jOrder, kOrder;
  unsigned short lOrder = ffdBox->GetlOrder();
  unsigned short mOrder = ffdBox->GetmOrder();
  unsigned short nOrder = ffdBox->GetnOrder();

  coordSupportCP = new su2double***[lOrder];
  for (iOrder = 0; iOrder < lOrder; iOrder++) {
    coordSupportCP[iOrder] = new su2double**[mOrder];
    for (jOrder = 0; jOrder < mOrder; jOrder++) {
      coordSupportCP[iOrder][jOrder] = new su2double*[nOrder];
      for (kOrder = 0; kOrder < nOrder; kOrder++) coordSupportCP[iOrder][jOrder][kOrder] = new su2double[nDim];
    }
  }

  /*--- Set base support control points according to the notation of Vtk for hexahedrons ---*/
  for (iDim = 0; iDim < nDim; iDim++) {
    coordSupportCP[0][0][0][iDim] = coordCornerPoints[0][iDim];
    coordSupportCP[lOrder - 1][0][0][iDim] = coordCornerPoints[1][iDim];
    coordSupportCP[lOrder - 1][mOrder - 1][0][iDim] = coordCornerPoints[2][iDim];
    coordSupportCP[0][mOrder - 1][0][iDim] = coordCornerPoints[3][iDim];
    coordSupportCP[0][0][nOrder - 1][iDim] = coordCornerPoints[4][iDim];
    coordSupportCP[lOrder - 1][0][nOrder - 1][iDim] = coordCornerPoints[5][iDim];
    coordSupportCP[lOrder - 1][mOrder - 1][nOrder - 1][iDim] = coordCornerPoints[6][iDim];
    coordSupportCP[0][mOrder - 1][nOrder - 1][iDim] = coordCornerPoints[7][iDim];
  }

  /*--- Fill the rest of the cubic matrix of support control points with uniform spacing  ---*/
  for (iOrder = 0; iOrder < lOrder; iOrder++)
    for (jOrder = 0; jOrder < mOrder; jOrder++)
      for (kOrder = 0; kOrder < nOrder; kOrder++) {
        coordSupportCP[iOrder][jOrder][kOrder][0] =
            coordCornerPoints[0][0] +
            su2double(iOrder) / su2double(lOrder - 1) * (coordCornerPoints[1][0] - coordCornerPoints[0][0]);
        coordSupportCP[iOrder][jOrder][kOrder][1] =
            coordCornerPoints[0][1] +
            su2double(jOrder) / su2double(mOrder - 1) * (coordCornerPoints[3][1] - coordCornerPoints[0][1]);
        coordSupportCP[iOrder][jOrder][kOrder][2] =
            coordCornerPoints[0][2] +
            su2double(kOrder) / su2double(nOrder - 1) * (coordCornerPoints[4][2] - coordCornerPoints[0][2]);
      }
}

void CFreeFormDefBox::SetSupportCPChange(CFreeFormDefBox* ffdBox) {
  unsigned short iDim, iOrder, jOrder, kOrder;
  su2double *cartCoordNew, *valParamCoord;
  unsigned short lOrder = ffdBox->GetlOrder();
  unsigned short mOrder = ffdBox->GetmOrder();
  unsigned short nOrder = ffdBox->GetnOrder();

  auto**** paramCoordSupportCP = new su2double***[lOrder];
  for (iOrder = 0; iOrder < lOrder; iOrder++) {
    paramCoordSupportCP[iOrder] = new su2double**[mOrder];
    for (jOrder = 0; jOrder < mOrder; jOrder++) {
      paramCoordSupportCP[iOrder][jOrder] = new su2double*[nOrder];
      for (kOrder = 0; kOrder < nOrder; kOrder++) paramCoordSupportCP[iOrder][jOrder][kOrder] = new su2double[nDim];
    }
  }

  for (iOrder = 0; iOrder < lOrder; iOrder++)
    for (jOrder = 0; jOrder < mOrder; jOrder++)
      for (kOrder = 0; kOrder < nOrder; kOrder++)
        for (iDim = 0; iDim < nDim; iDim++)
          paramCoordSupportCP[iOrder][jOrder][kOrder][iDim] = coordSupportCP[iOrder][jOrder][kOrder][iDim];

  for (iDim = 0; iDim < nDim; iDim++) {
    coordControlPoints[0][0][0][iDim] = ffdBox->GetCoordCornerPoints(iDim, 0);
    coordControlPoints[1][0][0][iDim] = ffdBox->GetCoordCornerPoints(iDim, 1);
    coordControlPoints[1][1][0][iDim] = ffdBox->GetCoordCornerPoints(iDim, 2);
    coordControlPoints[0][1][0][iDim] = ffdBox->GetCoordCornerPoints(iDim, 3);
    coordControlPoints[0][0][1][iDim] = ffdBox->GetCoordCornerPoints(iDim, 4);
    coordControlPoints[1][0][1][iDim] = ffdBox->GetCoordCornerPoints(iDim, 5);
    coordControlPoints[1][1][1][iDim] = ffdBox->GetCoordCornerPoints(iDim, 6);
    coordControlPoints[0][1][1][iDim] = ffdBox->GetCoordCornerPoints(iDim, 7);
  }

  for (iOrder = 0; iOrder < ffdBox->GetlOrder(); iOrder++) {
    for (jOrder = 0; jOrder < ffdBox->GetmOrder(); jOrder++) {
      for (kOrder = 0; kOrder < ffdBox->GetnOrder(); kOrder++) {
        valParamCoord = paramCoordSupportCP[iOrder][jOrder][kOrder];
        cartCoordNew = EvalCartesianCoord(valParamCoord);
        ffdBox->SetCoordControlPoints(cartCoordNew, iOrder, jOrder, kOrder);
        ffdBox->SetCoordControlPointsCopy(cartCoordNew, iOrder, jOrder, kOrder);
      }
    }
  }
}

void CFreeFormDefBox::SetCart2CylControlPoints(CConfig* config) {
  unsigned short iDegree, jDegree, kDegree;
  su2double valCartCoord[3];
  su2double x0, y0, z0, xbar, ybar, zbar;

  x0 = config->GetFFDAxis(0);
  y0 = config->GetFFDAxis(1);
  z0 = config->GetFFDAxis(2);

  for (kDegree = 0; kDegree <= nDegree; kDegree++) {
    for (jDegree = 0; jDegree <= mDegree; jDegree++) {
      for (iDegree = 0; iDegree <= lDegree; iDegree++) {
        valCartCoord[0] = coordControlPoints[iDegree][jDegree][kDegree][0];
        valCartCoord[1] = coordControlPoints[iDegree][jDegree][kDegree][1];
        valCartCoord[2] = coordControlPoints[iDegree][jDegree][kDegree][2];

        xbar = valCartCoord[0] - x0;
        ybar = valCartCoord[1] - y0;
        zbar = valCartCoord[2] - z0;

        coordControlPoints[iDegree][jDegree][kDegree][0] = sqrt(ybar * ybar + zbar * zbar);
        coordControlPoints[iDegree][jDegree][kDegree][1] = atan2(zbar, ybar);
        if (coordControlPoints[iDegree][jDegree][kDegree][1] > PI_NUMBER / 2.0)
          coordControlPoints[iDegree][jDegree][kDegree][1] -= 2.0 * PI_NUMBER;
        coordControlPoints[iDegree][jDegree][kDegree][2] = xbar;

        valCartCoord[0] = coordControlPointsCopy[iDegree][jDegree][kDegree][0];
        valCartCoord[1] = coordControlPointsCopy[iDegree][jDegree][kDegree][1];
        valCartCoord[2] = coordControlPointsCopy[iDegree][jDegree][kDegree][2];

        xbar = valCartCoord[0] - x0;
        ybar = valCartCoord[1] - y0;
        zbar = valCartCoord[2] - z0;

        coordControlPointsCopy[iDegree][jDegree][kDegree][0] = sqrt(ybar * ybar + zbar * zbar);
        coordControlPointsCopy[iDegree][jDegree][kDegree][1] = atan2(zbar, ybar);
        if (coordControlPointsCopy[iDegree][jDegree][kDegree][1] > PI_NUMBER / 2.0)
          coordControlPointsCopy[iDegree][jDegree][kDegree][1] -= 2.0 * PI_NUMBER;
        coordControlPointsCopy[iDegree][jDegree][kDegree][2] = xbar;
      }
    }
  }
}

void CFreeFormDefBox::SetCyl2CartControlPoints(CConfig* config) {
  unsigned short iDegree, jDegree, kDegree;
  su2double polarCoord[3];

  su2double x0, y0, z0, xbar, ybar, zbar;
  x0 = config->GetFFDAxis(0);
  y0 = config->GetFFDAxis(1);
  z0 = config->GetFFDAxis(2);

  for (kDegree = 0; kDegree <= nDegree; kDegree++) {
    for (jDegree = 0; jDegree <= mDegree; jDegree++) {
      for (iDegree = 0; iDegree <= lDegree; iDegree++) {
        polarCoord[0] = coordControlPoints[iDegree][jDegree][kDegree][0];
        polarCoord[1] = coordControlPoints[iDegree][jDegree][kDegree][1];
        polarCoord[2] = coordControlPoints[iDegree][jDegree][kDegree][2];

        xbar = polarCoord[2];
        ybar = polarCoord[0] * cos(polarCoord[1]);
        zbar = polarCoord[0] * sin(polarCoord[1]);

        polarCoord[0] = xbar + x0;
        polarCoord[1] = ybar + y0;
        polarCoord[2] = zbar + z0;

        coordControlPoints[iDegree][jDegree][kDegree][0] = polarCoord[0];
        coordControlPoints[iDegree][jDegree][kDegree][1] = polarCoord[1];
        coordControlPoints[iDegree][jDegree][kDegree][2] = polarCoord[2];
      }
    }
  }
}

void CFreeFormDefBox::SetCart2CylCornerPoints(CConfig* config) {
  unsigned short iCornerPoint;
  su2double* valCartCoord;
  su2double x0, y0, z0, xbar, ybar, zbar;

  x0 = config->GetFFDAxis(0);
  y0 = config->GetFFDAxis(1);
  z0 = config->GetFFDAxis(2);

  for (iCornerPoint = 0; iCornerPoint < 8; iCornerPoint++) {
    valCartCoord = GetCoordCornerPoints(iCornerPoint);
    xbar = valCartCoord[0] - x0;
    ybar = valCartCoord[1] - y0;
    zbar = valCartCoord[2] - z0;

    valCartCoord[0] = sqrt(ybar * ybar + zbar * zbar);
    valCartCoord[1] = atan2(zbar, ybar);
    if (valCartCoord[1] > PI_NUMBER / 2.0) valCartCoord[1] -= 2.0 * PI_NUMBER;
    valCartCoord[2] = xbar;
  }
}

void CFreeFormDefBox::SetCyl2CartCornerPoints(CConfig* config) {
  unsigned short iCornerPoint;
  su2double* polarCoord;
  su2double x0, y0, z0, xbar, ybar, zbar;

  x0 = config->GetFFDAxis(0);
  y0 = config->GetFFDAxis(1);
  z0 = config->GetFFDAxis(2);

  for (iCornerPoint = 0; iCornerPoint < 8; iCornerPoint++) {
    polarCoord = GetCoordCornerPoints(iCornerPoint);

    xbar = polarCoord[2];
    ybar = polarCoord[0] * cos(polarCoord[1]);
    zbar = polarCoord[0] * sin(polarCoord[1]);

    polarCoord[0] = xbar + x0;
    polarCoord[1] = ybar + y0;
    polarCoord[2] = zbar + z0;
  }
}

void CFreeFormDefBox::SetCart2SpheControlPoints(CConfig* config) {
  unsigned short iDegree, jDegree, kDegree;
  su2double valCartCoord[3];
  su2double x0, y0, z0, xbar, ybar, zbar;

  x0 = config->GetFFDAxis(0);
  y0 = config->GetFFDAxis(1);
  z0 = config->GetFFDAxis(2);

  for (kDegree = 0; kDegree <= nDegree; kDegree++) {
    for (jDegree = 0; jDegree <= mDegree; jDegree++) {
      for (iDegree = 0; iDegree <= lDegree; iDegree++) {
        valCartCoord[0] = coordControlPoints[iDegree][jDegree][kDegree][0];
        valCartCoord[1] = coordControlPoints[iDegree][jDegree][kDegree][1];
        valCartCoord[2] = coordControlPoints[iDegree][jDegree][kDegree][2];

        xbar = valCartCoord[0] - x0;
        ybar = valCartCoord[1] - y0;
        zbar = valCartCoord[2] - z0;

        coordControlPoints[iDegree][jDegree][kDegree][0] = sqrt(xbar * xbar + ybar * ybar + zbar * zbar);
        coordControlPoints[iDegree][jDegree][kDegree][1] = atan2(zbar, ybar);
        if (coordControlPoints[iDegree][jDegree][kDegree][1] > PI_NUMBER / 2.0)
          coordControlPoints[iDegree][jDegree][kDegree][1] -= 2.0 * PI_NUMBER;
        coordControlPoints[iDegree][jDegree][kDegree][2] =
            acos(xbar / coordControlPoints[iDegree][jDegree][kDegree][0]);

        valCartCoord[0] = coordControlPointsCopy[iDegree][jDegree][kDegree][0];
        valCartCoord[1] = coordControlPointsCopy[iDegree][jDegree][kDegree][1];
        valCartCoord[2] = coordControlPointsCopy[iDegree][jDegree][kDegree][2];

        xbar = valCartCoord[0] - x0;
        ybar = valCartCoord[1] - y0;
        zbar = valCartCoord[2] - z0;

        coordControlPointsCopy[iDegree][jDegree][kDegree][0] = sqrt(xbar * xbar + ybar * ybar + zbar * zbar);
        coordControlPointsCopy[iDegree][jDegree][kDegree][1] = atan2(zbar, ybar);
        if (coordControlPointsCopy[iDegree][jDegree][kDegree][1] > PI_NUMBER / 2.0)
          coordControlPointsCopy[iDegree][jDegree][kDegree][1] -= 2.0 * PI_NUMBER;
        coordControlPointsCopy[iDegree][jDegree][kDegree][2] =
            acos(xbar / coordControlPointsCopy[iDegree][jDegree][kDegree][0]);
      }
    }
  }
}

void CFreeFormDefBox::SetSphe2CartControlPoints(CConfig* config) {
  unsigned short iDegree, jDegree, kDegree;
  su2double polarCoord[3];

  su2double x0, y0, z0, xbar, ybar, zbar;
  x0 = config->GetFFDAxis(0);
  y0 = config->GetFFDAxis(1);
  z0 = config->GetFFDAxis(2);

  for (kDegree = 0; kDegree <= nDegree; kDegree++) {
    for (jDegree = 0; jDegree <= mDegree; jDegree++) {
      for (iDegree = 0; iDegree <= lDegree; iDegree++) {
        polarCoord[0] = coordControlPoints[iDegree][jDegree][kDegree][0];
        polarCoord[1] = coordControlPoints[iDegree][jDegree][kDegree][1];
        polarCoord[2] = coordControlPoints[iDegree][jDegree][kDegree][2];

        xbar = polarCoord[0] * cos(polarCoord[2]);
        ybar = polarCoord[0] * cos(polarCoord[1]) * sin(polarCoord[2]);
        zbar = polarCoord[0] * sin(polarCoord[1]) * sin(polarCoord[2]);

        polarCoord[0] = xbar + x0;
        polarCoord[1] = ybar + y0;
        polarCoord[2] = zbar + z0;

        coordControlPoints[iDegree][jDegree][kDegree][0] = polarCoord[0];
        coordControlPoints[iDegree][jDegree][kDegree][1] = polarCoord[1];
        coordControlPoints[iDegree][jDegree][kDegree][2] = polarCoord[2];
      }
    }
  }
}

void CFreeFormDefBox::SetCart2SpheCornerPoints(CConfig* config) {
  unsigned short iCornerPoint;
  su2double* valCartCoord;
  su2double x0, y0, z0, xbar, ybar, zbar;

  x0 = config->GetFFDAxis(0);
  y0 = config->GetFFDAxis(1);
  z0 = config->GetFFDAxis(2);

  for (iCornerPoint = 0; iCornerPoint < 8; iCornerPoint++) {
    valCartCoord = GetCoordCornerPoints(iCornerPoint);
    xbar = valCartCoord[0] - x0;
    ybar = valCartCoord[1] - y0;
    zbar = valCartCoord[2] - z0;

    valCartCoord[0] = sqrt(xbar * xbar + ybar * ybar + zbar * zbar);
    valCartCoord[1] = atan2(zbar, ybar);
    if (valCartCoord[1] > PI_NUMBER / 2.0) valCartCoord[1] -= 2.0 * PI_NUMBER;
    valCartCoord[2] = acos(xbar / valCartCoord[0]);
  }
}

void CFreeFormDefBox::SetSphe2CartCornerPoints(CConfig* config) {
  unsigned short iCornerPoint;
  su2double* polarCoord;
  su2double x0, y0, z0, xbar, ybar, zbar;

  x0 = config->GetFFDAxis(0);
  y0 = config->GetFFDAxis(1);
  z0 = config->GetFFDAxis(2);

  for (iCornerPoint = 0; iCornerPoint < 8; iCornerPoint++) {
    polarCoord = GetCoordCornerPoints(iCornerPoint);

    xbar = polarCoord[0] * cos(polarCoord[2]);
    ybar = polarCoord[0] * cos(polarCoord[1]) * sin(polarCoord[2]);
    zbar = polarCoord[0] * sin(polarCoord[1]) * sin(polarCoord[2]);

    polarCoord[0] = xbar + x0;
    polarCoord[1] = ybar + y0;
    polarCoord[2] = zbar + z0;
  }
}

void CFreeFormDefBox::SetCGNS(CGeometry* geometry, unsigned short iFFDBox, bool original) {
#ifdef HAVE_CGNS

  char ffdBoxFilename[MAX_STRING_SIZE];
  bool newFile;
  unsigned short iDim, iDegree, jDegree, kDegree;
  unsigned short outDim;
  unsigned int pos;
  char zonename[33];
  int ffdBoxCgnsFile;
  int cellDim, physDim;
  int cgnsBase = 0, cgnsFamily, cgnsZone, cgnsErr, dummy;
  const char* basename;

  /*--- FFD output is always 3D (even in 2D problems),
   this is important for debuging ---*/
  nDim = geometry->GetnDim();
  cellDim = nDim, physDim = 3;

  SPRINTF(ffdBoxFilename, "ffd_boxes.cgns");

  newFile = (original) && (iFFDBox == 0);

  if (newFile) {
    cgnsErr = cg_open(ffdBoxFilename, CG_MODE_WRITE, &ffdBoxCgnsFile);
    if (cgnsErr) cg_error_print();
    cgnsErr = cg_descriptor_write("Title", "Visualization of the FFD boxes generated by SU2_DEF.");
    if (cgnsErr) cg_error_print();
  } else {
    cgnsErr = cg_open(ffdBoxFilename, CG_MODE_MODIFY, &ffdBoxCgnsFile);
    if (cgnsErr) cg_error_print();
  }

  if (original) {
    basename = "Original_FFD";
  } else {
    basename = "Deformed_FFD";
  }

  if (iFFDBox == 0) {
    cgnsErr = cg_base_write(ffdBoxCgnsFile, basename, cellDim, physDim, &cgnsBase);
    if (cgnsErr) cg_error_print();
  }
  cgnsErr = cg_family_write(ffdBoxCgnsFile, cgnsBase, tag.c_str(), &cgnsFamily);
  if (cgnsErr) cg_error_print();

  cgsize_t dims[9];
  dims[0] = lDegree + 1;
  dims[1] = mDegree + 1;
  if (cellDim == 3) {
    dims[2] = nDegree + 1;
  }
  cgsize_t pointlen = 1;
  for (int ii = 0; ii < cellDim; ii++) {
    dims[ii + cellDim] = dims[ii] - 1;
    dims[ii + 2 * cellDim] = 0;
    pointlen *= dims[ii];
  }

  auto* buffer = new passivedouble[pointlen];
  SPRINTF(zonename, "SU2_Zone_%d", SU2_TYPE::Int(iFFDBox));

  cgnsErr = cg_zone_write(ffdBoxCgnsFile, cgnsBase, zonename, dims, CGNS_ENUMV(Structured), &cgnsZone);
  if (cgnsErr) cg_error_print();
  cgnsErr = cg_goto(ffdBoxCgnsFile, cgnsBase, zonename, 0, nullptr);
  if (cgnsErr) cg_error_print();
  cgnsErr = cg_famname_write(tag.c_str());
  if (cgnsErr) cg_error_print();

  const char* coordNames[3] = {"CoordinateX", "CoordinateY", "CoordinateZ"};
  for (iDim = 0; iDim < nDim; iDim++) {
    outDim = nDim == 2 ? 0 : nDegree;
    for (kDegree = 0; kDegree <= outDim; kDegree++) {
      for (jDegree = 0; jDegree <= mDegree; jDegree++) {
        for (iDegree = 0; iDegree <= lDegree; iDegree++) {
          pos = iDegree + jDegree * (lDegree + 1) + kDegree * (lDegree + 1) * (mDegree + 1);
          buffer[pos] = SU2_TYPE::GetValue(coordControlPoints[iDegree][jDegree][kDegree][iDim]);
        }
      }
    }
    cgnsErr =
        cg_coord_write(ffdBoxCgnsFile, cgnsBase, cgnsZone, CGNS_ENUMV(RealDouble), coordNames[iDim], buffer, &dummy);
    if (cgnsErr) cg_error_print();
  }
  if (nDim == 2) {
    std::fill_n(buffer, pointlen, 0.0);
    cgnsErr = cg_coord_write(ffdBoxCgnsFile, cgnsBase, cgnsZone, CGNS_ENUMV(RealDouble), coordNames[2], buffer, &dummy);
    if (cgnsErr) cg_error_print();
  }

  delete[] buffer;
  cgnsErr = cg_close(ffdBoxCgnsFile);
  if (cgnsErr) cg_error_print();
#else  // Not built with CGNS support
  cout << "CGNS file requested for FFD but SU2 was built without CGNS support. No file written"
       << "\n";
#endif
}

void CFreeFormDefBox::SetTecplot(CGeometry* geometry, unsigned short iFFDBox, bool original) {
  ofstream ffdBoxFile;
  char ffdBoxFilename[MAX_STRING_SIZE];
  bool newFile;
  unsigned short iDim, iDegree, jDegree, kDegree;

  /*--- FFD output is always 3D (even in 2D problems),
   this is important for debuging ---*/

  nDim = 3;

  SPRINTF(ffdBoxFilename, "ffd_boxes.dat");

  newFile = (original) && (iFFDBox == 0);

  if (newFile) {
    ffdBoxFile.open(ffdBoxFilename, ios::out);
    ffdBoxFile << "TITLE = \"Visualization of the FFD boxes generated by SU2_DEF.\"" << endl;
    if (nDim == 2)
      ffdBoxFile << R"(VARIABLES = "x", "y")" << endl;
    else
      ffdBoxFile << R"(VARIABLES = "x", "y", "z")" << endl;
  } else
    ffdBoxFile.open(ffdBoxFilename, ios::out | ios::app);

  ffdBoxFile << "ZONE T= \"" << tag;
  if (original)
    ffdBoxFile << " (Original FFD)\"";
  else
    ffdBoxFile << " (Deformed FFD)\"";
  if (nDim == 2)
    ffdBoxFile << ", I=" << lDegree + 1 << ", J=" << mDegree + 1 << ", DATAPACKING=POINT" << endl;
  else
    ffdBoxFile << ", I=" << lDegree + 1 << ", J=" << mDegree + 1 << ", K=" << nDegree + 1 << ", DATAPACKING=POINT"
               << endl;

  ffdBoxFile.precision(15);

  if (nDim == 2) {
    for (jDegree = 0; jDegree <= mDegree; jDegree++) {
      for (iDegree = 0; iDegree <= lDegree; iDegree++) {
        for (iDim = 0; iDim < nDim; iDim++)
          ffdBoxFile << scientific << coordControlPoints[iDegree][jDegree][0][iDim] << "\t";
        ffdBoxFile << "\n";
      }
    }
  } else {
    for (kDegree = 0; kDegree <= nDegree; kDegree++) {
      for (jDegree = 0; jDegree <= mDegree; jDegree++) {
        for (iDegree = 0; iDegree <= lDegree; iDegree++) {
          for (iDim = 0; iDim < nDim; iDim++)
            ffdBoxFile << scientific << coordControlPoints[iDegree][jDegree][kDegree][iDim] << "\t";
          ffdBoxFile << "\n";
        }
      }
    }
  }

  ffdBoxFile.close();
}

void CFreeFormDefBox::SetParaview(CGeometry* geometry, unsigned short iFFDBox, bool original) {
  ofstream ffdBoxFile;
  char ffdBoxFilename[MAX_STRING_SIZE];
  bool newFile;
  unsigned short iDim, iDegree, jDegree, kDegree;

  nDim = geometry->GetnDim();

  newFile = original;

  if (newFile)
    SPRINTF(ffdBoxFilename, "ffd_boxes_%d.vtk", SU2_TYPE::Int(iFFDBox));
  else
    SPRINTF(ffdBoxFilename, "ffd_boxes_def_%d.vtk", SU2_TYPE::Int(iFFDBox));

  ffdBoxFile.open(ffdBoxFilename, ios::out);
  ffdBoxFile << "# vtk DataFile Version 3.0" << endl;
  ffdBoxFile << "vtk output" << endl;
  ffdBoxFile << "ASCII" << endl;
  ffdBoxFile << "DATASET STRUCTURED_GRID" << endl;

  if (nDim == 2)
    ffdBoxFile << "DIMENSIONS " << lDegree + 1 << " " << mDegree + 1 << " " << 1 << endl;
  else
    ffdBoxFile << "DIMENSIONS " << lDegree + 1 << " " << mDegree + 1 << " " << nDegree + 1 << endl;
  if (nDim == 2)
    ffdBoxFile << "POINTS " << (lDegree + 1) * (mDegree + 1) << " float" << endl;
  else
    ffdBoxFile << "POINTS " << (lDegree + 1) * (mDegree + 1) * (nDegree + 1) << " float" << endl;

  ffdBoxFile.precision(15);

  if (nDim == 2) {
    for (jDegree = 0; jDegree <= mDegree; jDegree++) {
      for (iDegree = 0; iDegree <= lDegree; iDegree++) {
        for (iDim = 0; iDim < nDim; iDim++)
          ffdBoxFile << scientific << coordControlPoints[iDegree][jDegree][0][iDim] << "\t";
        ffdBoxFile << " 0.0 \n";
      }
    }
  } else {
    for (kDegree = 0; kDegree <= nDegree; kDegree++) {
      for (jDegree = 0; jDegree <= mDegree; jDegree++) {
        for (iDegree = 0; iDegree <= lDegree; iDegree++) {
          for (iDim = 0; iDim < nDim; iDim++)
            ffdBoxFile << scientific << coordControlPoints[iDegree][jDegree][kDegree][iDim] << "\t";
          ffdBoxFile << "\n";
        }
      }
    }
  }

  ffdBoxFile.close();
}

su2double* CFreeFormDefBox::GetParametricCoordAnalytical(const su2double* valCartCoord) {
  unsigned short iDim;
  su2double *e1, *e2, *e3, *e12, *e23, *e13, *p;

  /*--- Auxiliary Basis Vectors of the deformed FFDBox ---*/
  e1 = new su2double[3];
  e2 = new su2double[3];
  e3 = new su2double[3];
  for (iDim = 0; iDim < nDim; iDim++) {
    e1[iDim] = coordCornerPoints[1][iDim] - coordCornerPoints[0][iDim];
    e2[iDim] = coordCornerPoints[3][iDim] - coordCornerPoints[0][iDim];
    e3[iDim] = coordCornerPoints[4][iDim] - coordCornerPoints[0][iDim];
  }

  /*--- Respective Cross-Products ---*/
  e12 = new su2double[3];
  e23 = new su2double[3];
  e13 = new su2double[3];
  CrossProduct(e1, e2, e12);
  CrossProduct(e1, e3, e13);
  CrossProduct(e2, e3, e23);

  /*--- p is Tranlated vector from the origin ---*/
  p = new su2double[3];
  for (iDim = 0; iDim < nDim; iDim++) p[iDim] = valCartCoord[iDim] - coordCornerPoints[0][iDim];

  paramCoord[0] = DotProduct(e23, p) / DotProduct(e23, e1);
  paramCoord[1] = DotProduct(e13, p) / DotProduct(e13, e2);
  paramCoord[2] = DotProduct(e12, p) / DotProduct(e12, e3);

  delete[] e1;
  delete[] e2;
  delete[] e3;
  delete[] e12;
  delete[] e23;
  delete[] e13;
  delete[] p;

  return paramCoord;
}

su2double* CFreeFormDefBox::EvalCartesianCoord(su2double* valParamCoord) const {
  unsigned short iDim, iDegree, jDegree, kDegree;

  for (iDim = 0; iDim < nDim; iDim++) cartCoord[iDim] = 0.0;

  for (iDegree = 0; iDegree <= lDegree; iDegree++)
    for (jDegree = 0; jDegree <= mDegree; jDegree++)
      for (kDegree = 0; kDegree <= nDegree; kDegree++)
        for (iDim = 0; iDim < nDim; iDim++) {
          cartCoord[iDim] += coordControlPoints[iDegree][jDegree][kDegree][iDim] *
                             blendingFunction[0]->GetBasis(iDegree, valParamCoord[0]) *
                             blendingFunction[1]->GetBasis(jDegree, valParamCoord[1]) *
                             blendingFunction[2]->GetBasis(kDegree, valParamCoord[2]);
        }

  return cartCoord;
}

su2double* CFreeFormDefBox::GetFFDGradient(su2double* coord, su2double* xyz) {
  unsigned short iDim, jDim, lmn[3];

  /*--- Set the Degree of the spline ---*/

  lmn[0] = lDegree;
  lmn[1] = mDegree;
  lmn[2] = nDegree;

  for (iDim = 0; iDim < nDim; iDim++) gradient[iDim] = 0.0;

  for (iDim = 0; iDim < nDim; iDim++)
    for (jDim = 0; jDim < nDim; jDim++)
      gradient[jDim] += GetDerivative2(coord, iDim, xyz, lmn) * GetDerivative3(coord, iDim, jDim, lmn);

  return gradient;
}

void CFreeFormDefBox::GetFFDHessian(su2double* uvw, su2double* xyz, su2double** valHessian) {
  unsigned short iDim, jDim, lmn[3];

  /*--- Set the Degree of the spline ---*/

  lmn[0] = lDegree;
  lmn[1] = mDegree;
  lmn[2] = nDegree;

  for (iDim = 0; iDim < nDim; iDim++)
    for (jDim = 0; jDim < nDim; jDim++) valHessian[iDim][jDim] = 0.0;

  /*--- Note that being all the functions linear combinations of polynomials, they are C^\infty,
   and the Hessian will be symmetric; no need to compute the under-diagonal part, for example ---*/

  for (iDim = 0; iDim < nDim; iDim++) {
    valHessian[0][0] += 2.0 * GetDerivative3(uvw, iDim, 0, lmn) * GetDerivative3(uvw, iDim, 0, lmn) +
                        GetDerivative2(uvw, iDim, xyz, lmn) * GetDerivative5(uvw, iDim, 0, 0, lmn);

    valHessian[1][1] += 2.0 * GetDerivative3(uvw, iDim, 1, lmn) * GetDerivative3(uvw, iDim, 1, lmn) +
                        GetDerivative2(uvw, iDim, xyz, lmn) * GetDerivative5(uvw, iDim, 1, 1, lmn);

    valHessian[2][2] += 2.0 * GetDerivative3(uvw, iDim, 2, lmn) * GetDerivative3(uvw, iDim, 2, lmn) +
                        GetDerivative2(uvw, iDim, xyz, lmn) * GetDerivative5(uvw, iDim, 2, 2, lmn);

    valHessian[0][1] += 2.0 * GetDerivative3(uvw, iDim, 0, lmn) * GetDerivative3(uvw, iDim, 1, lmn) +
                        GetDerivative2(uvw, iDim, xyz, lmn) * GetDerivative5(uvw, iDim, 0, 1, lmn);

    valHessian[0][2] += 2.0 * GetDerivative3(uvw, iDim, 0, lmn) * GetDerivative3(uvw, iDim, 2, lmn) +
                        GetDerivative2(uvw, iDim, xyz, lmn) * GetDerivative5(uvw, iDim, 0, 2, lmn);

    valHessian[1][2] += 2.0 * GetDerivative3(uvw, iDim, 1, lmn) * GetDerivative3(uvw, iDim, 2, lmn) +
                        GetDerivative2(uvw, iDim, xyz, lmn) * GetDerivative5(uvw, iDim, 1, 2, lmn);
  }

  valHessian[1][0] = valHessian[0][1];
  valHessian[2][0] = valHessian[0][2];
  valHessian[2][1] = valHessian[1][2];
}

su2double* CFreeFormDefBox::GetParametricCoordIterative(unsigned long iPoint, su2double* xyz,
                                                        const su2double* paramCoordGuess, CConfig* config) {
  su2double *indepTerm, sorFactor = 1.0, minNormError, normError, determinant, adjHessian[3][3],
                        temp[3] = {0.0, 0.0, 0.0};
  unsigned short iDim, jDim, randonCounter;
  unsigned long iter;

  su2double tol = config->GetFFDTol() * 1E-3;
  unsigned short itMax = config->GetnFFDIter();
  unsigned short randomTrials = 500;

  /*--- Allocate the Hessian ---*/

  hessian = new su2double*[nDim];
  indepTerm = new su2double[nDim];
  for (iDim = 0; iDim < nDim; iDim++) {
    hessian[iDim] = new su2double[nDim];
    paramCoord[iDim] = paramCoordGuess[iDim];
    indepTerm[iDim] = 0.0;
  }

  randonCounter = 0;
  minNormError = 1E6;

  /*--- External iteration ---*/

  for (iter = 0; iter < (unsigned long)itMax * randomTrials; iter++) {
    /*--- The independent term of the solution of our system is -Gradient(sol_old) ---*/

    gradient = GetFFDGradient(paramCoord, xyz);

    for (iDim = 0; iDim < nDim; iDim++) indepTerm[iDim] = -gradient[iDim];

    /*--- Hessian = The Matrix of our system, getHessian(sol_old,xyz,...) ---*/

    GetFFDHessian(paramCoord, xyz, hessian);

    /*--- Adjoint to Hessian ---*/

    adjHessian[0][0] = hessian[1][1] * hessian[2][2] - hessian[1][2] * hessian[2][1];
    adjHessian[0][1] = hessian[0][2] * hessian[2][1] - hessian[0][1] * hessian[2][2];
    adjHessian[0][2] = hessian[0][1] * hessian[1][2] - hessian[0][2] * hessian[1][1];
    adjHessian[1][0] = hessian[1][2] * hessian[2][0] - hessian[1][0] * hessian[2][2];
    adjHessian[1][1] = hessian[0][0] * hessian[2][2] - hessian[0][2] * hessian[2][0];
    adjHessian[1][2] = hessian[0][2] * hessian[1][0] - hessian[0][0] * hessian[1][2];
    adjHessian[2][0] = hessian[1][0] * hessian[2][1] - hessian[1][1] * hessian[2][0];
    adjHessian[2][1] = hessian[0][1] * hessian[2][0] - hessian[0][0] * hessian[2][1];
    adjHessian[2][2] = hessian[0][0] * hessian[1][1] - hessian[0][1] * hessian[1][0];

    /*--- determinant of Hessian ---*/

    determinant =
        hessian[0][0] * adjHessian[0][0] + hessian[0][1] * adjHessian[1][0] + hessian[0][2] * adjHessian[2][0];

    /*--- Hessian inverse ---*/

    if (determinant != 0) {
      for (iDim = 0; iDim < nDim; iDim++) {
        temp[iDim] = 0.0;
        for (jDim = 0; jDim < nDim; jDim++) {
          temp[iDim] += adjHessian[iDim][jDim] * indepTerm[jDim] / determinant;
        }
      }
      for (iDim = 0; iDim < nDim; iDim++) {
        indepTerm[iDim] = temp[iDim];
      }
    }

    /*--- Update with Successive over-relaxation ---*/

    for (iDim = 0; iDim < nDim; iDim++) {
      paramCoord[iDim] = (1.0 - sorFactor) * paramCoord[iDim] + sorFactor * (paramCoord[iDim] + indepTerm[iDim]);
    }

    /*--- If the gradient is small, we have converged ---*/

    if ((fabs(indepTerm[0]) < tol) && (fabs(indepTerm[1]) < tol) && (fabs(indepTerm[2]) < tol)) break;

    /*--- Compute the norm of the error ---*/

    normError = 0.0;
    for (iDim = 0; iDim < nDim; iDim++) normError += indepTerm[iDim] * indepTerm[iDim];
    normError = sqrt(normError);

    minNormError = min(normError, minNormError);

    /*--- If we have no convergence with randomTrials iterations probably we are in a local minima. ---*/

    if (((iter % itMax) == 0) && (iter != 0)) {
      randonCounter++;
      if (randonCounter == randomTrials) {
        cout << endl
             << "Unknown point: " << iPoint << " (" << xyz[0] << ", " << xyz[1] << ", " << xyz[2]
             << "). Min Error: " << minNormError << ". Iter: " << iter << "." << endl;
      } else {
        sorFactor = 0.1;
        for (iDim = 0; iDim < nDim; iDim++) paramCoord[iDim] = su2double(rand()) / su2double(RAND_MAX);
      }
    }

    /* --- Splines are not defined outside of [0,1]. So if the parametric coords are outside of
     *  [0,1] the step was too big and we have to use a smaller relaxation factor. ---*/

    if ((config->GetFFDBlending() == BSPLINE_UNIFORM) &&
        (((paramCoord[0] < 0.0) || (paramCoord[0] > 1.0)) || ((paramCoord[1] < 0.0) || (paramCoord[1] > 1.0)) ||
         ((paramCoord[2] < 0.0) || (paramCoord[2] > 1.0)))) {
      for (iDim = 0; iDim < nDim; iDim++) {
        paramCoord[iDim] = paramCoordGuess[iDim];
      }
      sorFactor = 0.9 * sorFactor;
    }
  }

  for (iDim = 0; iDim < nDim; iDim++) delete[] hessian[iDim];
  delete[] hessian;
  delete[] indepTerm;

  /*--- The code has hit the max number of iterations ---*/

  if (iter == (unsigned long)itMax * randomTrials) {
    cout << "Unknown point: (" << xyz[0] << ", " << xyz[1] << ", " << xyz[2]
         << "). Increase the value of FFD_ITERATIONS." << endl;
  }

  /*--- Real Solution is now ParamCoord; Return it ---*/

  return paramCoord;
}

bool CFreeFormDefBox::CheckPointInsideFFD(const su2double* coord) const {
  /*--- Indices of the FFD box. Note that the front face is labelled 0,1,2,3 and the back face is 4,5,6,7 ---*/

  unsigned short index[6][5] = {{0, 1, 2, 3, 0},   // front side
                                {1, 5, 6, 2, 1},   // right side
                                {2, 6, 7, 3, 2},   // top side
                                {3, 7, 4, 0, 3},   // left side
                                {4, 5, 1, 0, 4},   // bottom side
                                {4, 7, 6, 5, 4}};  // back side

  /*--- The current approach is to subdivide each of the 6 faces of the hexahedral FFD box into 4 triangles by defining
   a supporting middle point. This allows nonplanar FFD boxes. Note that the definition of the FFD box is as follows:
   the FFD box is a 6-sided die and we are looking at the side "1". The opposite side is side "6". If we are looking at
   side "1", we define the nodes counterclockwise. If we are looking at side "6", we define the face clockwise. ---*/

  /*--- Loop over the faces of the FFD box. ---*/

  for (unsigned short iFace = 0; iFace < 6; iFace++) {
    /*--- Every face needs an interpolated middle point for the triangles. ---*/

    su2double capP[3] = {0.0, 0.0, 0.0};
    for (int p = 0; p < 4; p++) {
      capP[0] += 0.25 * coordCornerPoints[index[iFace][p]][0];
      capP[1] += 0.25 * coordCornerPoints[index[iFace][p]][1];
      capP[2] += 0.25 * coordCornerPoints[index[iFace][p]][2];
    }

    /*--- Loop over the 4 triangles making up the FFD box. The sign should be equal for all distances. ---*/

    for (int iNode = 0; iNode < 4; iNode++) {
      const su2double* plane[] = {capP, coordCornerPoints[index[iFace][iNode]],
                                  coordCornerPoints[index[iFace][iNode + 1]]};
      if (GeometryToolbox::PointToPlaneDistance(plane, coord) < 0) {
        return false;
      }
    }
  }
  return true;
}

su2double CFreeFormDefBox::GetDerivative1(su2double* uvw, unsigned short diff, unsigned short* ijk,
                                          unsigned short* lmn) const {
  unsigned short iDim;
  su2double value = 0.0;

  value = blendingFunction[diff]->GetDerivative(ijk[diff], uvw[diff], 1);
  for (iDim = 0; iDim < nDim; iDim++)
    if (iDim != diff) value *= blendingFunction[iDim]->GetBasis(ijk[iDim], uvw[iDim]);

  return value;
}

su2double CFreeFormDefBox::GetDerivative2(su2double* uvw, unsigned short dim, const su2double* xyz,
                                          const unsigned short* lmn) const {
  unsigned short iDegree, jDegree, kDegree;
  su2double value = 0.0;

  for (iDegree = 0; iDegree <= lmn[0]; iDegree++)
    for (jDegree = 0; jDegree <= lmn[1]; jDegree++)
      for (kDegree = 0; kDegree <= lmn[2]; kDegree++) {
        value += coordControlPoints[iDegree][jDegree][kDegree][dim] * blendingFunction[0]->GetBasis(iDegree, uvw[0]) *
                 blendingFunction[1]->GetBasis(jDegree, uvw[1]) * blendingFunction[2]->GetBasis(kDegree, uvw[2]);
      }

  return 2.0 * (value - xyz[dim]);
}

su2double CFreeFormDefBox::GetDerivative3(su2double* uvw, unsigned short dim, unsigned short diffThis,
                                          unsigned short* lmn) const {
  unsigned short iDegree, jDegree, kDegree, iDim;
  su2double value = 0;

  auto* ijk = new unsigned short[nDim];

  for (iDim = 0; iDim < nDim; iDim++) ijk[iDim] = 0;

  for (iDegree = 0; iDegree <= lmn[0]; iDegree++)
    for (jDegree = 0; jDegree <= lmn[1]; jDegree++)
      for (kDegree = 0; kDegree <= lmn[2]; kDegree++) {
        ijk[0] = iDegree;
        ijk[1] = jDegree;
        ijk[2] = kDegree;
        value += coordControlPoints[iDegree][jDegree][kDegree][dim] * GetDerivative1(uvw, diffThis, ijk, lmn);
      }

  delete[] ijk;

  return value;
}

su2double CFreeFormDefBox::GetDerivative4(su2double* uvw, unsigned short diff, unsigned short diff2,
                                          unsigned short* ijk, unsigned short* lmn) const {
  unsigned short iDim;
  su2double value = 0.0;

  if (diff == diff2) {
    value = blendingFunction[diff]->GetDerivative(ijk[diff], uvw[diff], 2);
    for (iDim = 0; iDim < nDim; iDim++)
      if (iDim != diff) value *= blendingFunction[iDim]->GetBasis(ijk[iDim], uvw[iDim]);
  } else {
    value = blendingFunction[diff]->GetDerivative(ijk[diff], uvw[diff], 1) *
            blendingFunction[diff2]->GetDerivative(ijk[diff2], uvw[diff2], 1);
    for (iDim = 0; iDim < nDim; iDim++)
      if ((iDim != diff) && (iDim != diff2)) value *= blendingFunction[iDim]->GetBasis(ijk[iDim], uvw[iDim]);
  }

  return value;
}

su2double CFreeFormDefBox::GetDerivative5(su2double* uvw, unsigned short dim, unsigned short diffThis,
                                          unsigned short diffThisAlso, unsigned short* lmn) const {
  unsigned short iDegree, jDegree, kDegree, iDim;
  su2double value = 0.0;

  auto* ijk = new unsigned short[nDim];

  for (iDim = 0; iDim < nDim; iDim++) ijk[iDim] = 0;

  for (iDegree = 0; iDegree <= lmn[0]; iDegree++)
    for (jDegree = 0; jDegree <= lmn[1]; jDegree++)
      for (kDegree = 0; kDegree <= lmn[2]; kDegree++) {
        ijk[0] = iDegree;
        ijk[1] = jDegree;
        ijk[2] = kDegree;
        value +=
            coordControlPoints[iDegree][jDegree][kDegree][dim] * GetDerivative4(uvw, diffThis, diffThisAlso, ijk, lmn);
      }

  delete[] ijk;

  return value;
}
