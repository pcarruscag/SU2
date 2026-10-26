/*!
 * \file CBezierBlending.cpp
 * \brief Subroutines for Bezier blending for FFDs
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

#include "../../include/grid_movement/CBezierBlending.hpp"
#include "../../include/option_structure.hpp"

CBezierBlending::CBezierBlending(short valOrder, short nControlpoints) { SetOrder(valOrder, nControlpoints); }

CBezierBlending::~CBezierBlending() = default;

void CBezierBlending::SetOrder(short valOrder, short nControlpoints) {
  order = valOrder;
  degree = order - 1;
  binomial.resize(order + 1, 0.0);
}

su2double CBezierBlending::GetBasis(short i, su2double t) { return GetBernstein(degree, i, t); }

su2double CBezierBlending::GetBernstein(short n, short i, su2double t) {
  su2double value = 0.0;

  if (i > n) {
    value = 0.0;
    return value;
  }

  if (i == 0) {
    if (t == 0)
      value = 1.0;
    else if (t == 1)
      value = 0.0;
    else
      value = Binomial(n, i) * pow(t, i) * pow(1.0 - t, n - i);
  } else if (i == n) {
    if (t == 0)
      value = 0.0;
    else if (t == 1)
      value = 1.0;
    else
      value = pow(t, n);
  } else {
    if ((t == 0) || (t == 1)) value = 0.0;
    value = Binomial(n, i) * pow(t, i) * pow(1.0 - t, n - i);
  }

  return value;
}

su2double CBezierBlending::GetDerivative(short i, su2double t, short orderDer) {
  return GetBernsteinDerivative(degree, i, t, orderDer);
}

su2double CBezierBlending::GetBernsteinDerivative(short n, short i, su2double t, short orderDer) {
  su2double value = 0.0;

  /*--- Verify this subroutine, it provides negative n,
   which is a wrong value for GetBernstein ---*/

  if (orderDer == 0) {
    value = GetBernstein(n, i, t);
    return value;
  }

  if (i == 0) {
    value = n * (-GetBernsteinDerivative(n - 1, i, t, orderDer - 1));
    return value;
  }
  if (n == 0) {
    value = t;
    return value;
  } else {
    value =
        n * (GetBernsteinDerivative(n - 1, i - 1, t, orderDer - 1) - GetBernsteinDerivative(n - 1, i, t, orderDer - 1));
    return value;
  }

  return value;
}

su2double CBezierBlending::Binomial(unsigned short n, unsigned short m) {
  unsigned short i, j;
  su2double result;

  binomial[0] = 1.0;
  for (i = 1; i <= n; ++i) {
    binomial[i] = 1.0;
    for (j = i - 1U; j > 0; --j) {
      binomial[j] += binomial[j - 1U];
    }
  }

  result = binomial[m];
  if (fabs(result) < EPS * EPS) {
    result = 0.0;
  }

  return result;
}
