/*!
 * \file CBSplineBlending.cpp
 * \brief Subroutines for B-Spline blening for FFDs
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

#include "../../include/grid_movement/CBSplineBlending.hpp"
#include "../../include/parallelization/mpi_structure.hpp"

CBSplineBlending::CBSplineBlending(short valOrder, short nControlpoints) : CFreeFormBlending() {
  SetOrder(valOrder, nControlpoints);
}

CBSplineBlending::~CBSplineBlending() = default;

void CBSplineBlending::SetOrder(short valOrder, short nControlpoints) {
  unsigned short iKnot;

  order = valOrder;
  degree = order - 1;
  nControl = nControlpoints;

  knotSize = order + nControl;

  u.resize(knotSize, 0.0);

  /*--- Set up the knot vectors for open uniform B-Splines ---*/

  /*--- Note: the first knots are zero now.---*/

  /*--- The next knots are equidistantly distributed in [0,1] ---*/

  for (iKnot = 0; iKnot < nControl - order; iKnot++) {
    u[order + iKnot] = su2double(iKnot + 1) / su2double(nControl - order + 1);
  }
  for (iKnot = nControl - order; iKnot < nControl; iKnot++) {
    u[order + iKnot] = 1.0;
  }

  /*--- Allocate the temporary vectors for the basis evaluation ---*/

  n.resize(order, vector<su2double>(order, 0.0));
}

su2double CBSplineBlending::GetBasis(short i, su2double t) {
  /*--- Evaluation is based on the algorithm from "The NURBS Book (Les Piegl and Wayne Tiller)" ---*/

  /*--- Special cases ---*/

  if ((i == 0 && t == u[0]) || (i == (short)u.size() - 1 && t == u.back())) {
    return 1.0;
  }

  /*--- Local property of BSplines ---*/

  if ((t < u[i]) || (t >= u[i + order])) {
    return 0.0;
  }

  unsigned short j, k;
  su2double saved, temp;

  for (j = 0; j < order; j++) {
    if ((t >= u[i + j]) && (t < u[i + j + 1]))
      n[j][0] = 1.0;
    else
      n[j][0] = 0;
  }

  for (k = 1; k < order; k++) {
    if (n[0][k - 1] == 0.0)
      saved = 0.0;
    else
      saved = ((t - u[i]) * n[0][k - 1]) / (u[i + k] - u[i]);
    for (j = 0; j < order - k; j++) {
      if (n[j + 1][k - 1] == 0.0) {
        n[j][k] = saved;
        saved = 0.0;
      } else {
        temp = n[j + 1][k - 1] / (u[i + j + k + 1] - u[i + j + 1]);
        n[j][k] = saved + (u[i + j + k + 1] - t) * temp;
        saved = (t - u[i + j + 1]) * temp;
      }
    }
  }
  return n[0][order - 1];
}

su2double CBSplineBlending::GetDerivative(short i, su2double t, short orderDer) {
  if ((t < u[i]) || (t >= u[i + order])) {
    return 0.0;
  }

  /*--- Evaluate the i+p basis functions up to the order p (stored in the matrix N). ---*/

  GetBasis(i, t);

  /*--- Use the recursive definition for the derivative (hardcoded for 1st and 2nd derivative). ---*/

  if (orderDer == 0) {
    return n[0][order - 1];
  }

  if (orderDer == 1) {
    return (order - 1.0) / (1e-10 + u[i + order - 1] - u[i]) * n[0][order - 2] -
           (order - 1.0) / (1e-10 + u[i + order] - u[i + 1]) * n[1][order - 2];
  }

  if (orderDer == 2 && order > 2) {
    const su2double left = (order - 2.0) / (1e-10 + u[i + order - 2] - u[i]) * n[0][order - 3] -
                           (order - 2.0) / (1e-10 + u[i + order - 1] - u[i + 1]) * n[1][order - 3];

    const su2double right = (order - 2.0) / (1e-10 + u[i + order - 1] - u[i + 1]) * n[1][order - 3] -
                            (order - 2.0) / (1e-10 + u[i + order] - u[i + 2]) * n[2][order - 3];

    return (order - 1.0) / (1e-10 + u[i + order - 1] - u[i]) * left -
           (order - 1.0) / (1e-10 + u[i + order] - u[i + 1]) * right;
  }

  /*--- Higher order derivatives are not implemented, so we exit if they are requested. ---*/

  if (orderDer > 2) {
    SU2_MPI::Error("Higher order derivatives for BSplines are not implemented.", CURRENT_FUNCTION);
  }
  return 0.0;
}
