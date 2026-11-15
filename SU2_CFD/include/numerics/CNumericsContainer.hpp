/*!
 * \file CNumericsContainer.hpp
 * \brief Container of the numerics objects of a solver, one per term and per thread.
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

#include <cassert>
#include <initializer_list>
#include <memory>
#include <vector>

#include "../../../Common/include/option_structure.hpp"
#include "../../../Common/include/parallelization/omp_structure.hpp"

/*!
 * \class CNumericsContainer
 * \brief Owns the numerics objects of a solver: one object per term (CONV_TERM, VISC_TERM, ..., or FEA_TERM, ...)
 *        and per thread, since the numerics classes keep the state of the computation they are doing.
 * \tparam T - Base class of the numerics objects of the solver.
 */
template <class T>
class CNumericsContainer {
 private:
  std::vector<std::unique_ptr<T>> objects; /*!< \brief Objects, the one of term i and thread t at i + t * MAX_TERMS. */

 public:
  /*!
   * \brief Creates the objects of a term, one per thread.
   * \param[in] term - Position of the term (CONV_TERM, VISC_TERM, ...).
   * \param[in] factory - Function returning a new object (it is called once per thread).
   */
  template <class Factory>
  void Set(unsigned short term, const Factory& factory) {
    if (objects.empty()) objects.resize(MAX_TERMS * omp_get_max_threads());
    for (int thread = 0; thread < omp_get_max_threads(); ++thread) {
      objects[term + thread * MAX_TERMS].reset(factory());
    }
  }

  /*!
   * \brief Creates the objects of several terms with the same factory (separate objects for each term).
   * \param[in] terms - Positions of the terms.
   * \param[in] factory - Function returning a new object (it is called once per thread and term).
   */
  template <class Factory>
  void Set(std::initializer_list<unsigned short> terms, const Factory& factory) {
    for (const auto term : terms) Set(term, factory);
  }

  /*!
   * \brief Object of a term for a thread.
   * \param[in] term - Position of the term.
   * \param[in] thread - Thread.
   * \return The object, or nullptr if the term has none.
   */
  T* Get(unsigned short term, int thread) const {
    assert(term < MAX_TERMS);
    return objects.empty() ? nullptr : objects[term + thread * MAX_TERMS].get();
  }

  /*!
   * \brief Object of a term for the calling thread.
   * \param[in] term - Position of the term.
   * \return The object, or nullptr if the term has none.
   */
  T* Get(unsigned short term) const { return Get(term, omp_get_thread_num()); }
};
