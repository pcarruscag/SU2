/*!
 * \file vectorization.cpp
 * \brief Unit tests for the SIMD type and associated expression templates.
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

#include "catch.hpp"
#include "../../Common/include/parallelization/vectorization.hpp"

using namespace std;

template <class T, class U>
struct ArithmeticFun {
  static T f(T a, T b, T c, T d, U x, U y) { return pow((a + b - x * c) / y + pow(a * x - c / d, y), d); }
};

template <class T, class U>
struct logicFun {
  static T f(T a, T b, T c, T d, U x, U y) {
    // (b < a || b >= c) && ...
    return fmax(b < a, b >= fmin(c, -d)) * (abs(a) == abs(x)) * (abs(c) != abs(y));
  }
};

template <template <class, class> class Fun, class T, class U>
void ComputeAndCheck(T a, T b, T c, T d, U x, U y) {
  const auto result = Fun<T, U>::f(a, b, c, d, x, y);

  for (size_t k = 0; k < T::SIZE; ++k) {
    CHECK(result[k] == Fun<U, U>::f(a[k], b[k], c[k], d[k], x, y));
  }
}

TEST_CASE("SIMD INT", "[Vectorization]") {
  /*--- Integer types will use the expression templates. ---*/
  using Int = simd::Array<int>;

  Int a = 1, b = -3, c = 5, d = 2;
  int x = -1, y = 2;

  ComputeAndCheck<ArithmeticFun>(a, b, c, d, x, y);
  ComputeAndCheck<logicFun>(a, b, c, d, x, y);

  Int t = sign(a) + sign(b + c);
  for (size_t k = 0; k < Int::SIZE; ++k) {
    CHECK(t[k] == 2);
  }
}

TEST_CASE("SIMD DOUBLE", "[Vectorization]") {
  /*--- Double use the explicitly vectorized template specializations. ---*/
  using Double = simd::Array<double>;

  Double a = 1, b = -3, c = 5, d = 2;
  double x = -1, y = 2;

  ComputeAndCheck<ArithmeticFun>(a, b, c, d, x, y);
  ComputeAndCheck<logicFun>(a, b, c, d, x, y);

  Double t = sqrt(pow(b, 2) * c + d * y + a + x);
  for (size_t k = 0; k < Double::SIZE; ++k) {
    CHECK(t[k] == 7);
  }
}
