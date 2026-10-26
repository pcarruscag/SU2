/*!
 * \file template.cpp
 * \brief Empty implementation of numerics templates, see .hpp file.
 * \author F. Palacios, T. Economon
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

#include "../../include/numerics/template.hpp"

CConvectiveTemplate::CConvectiveTemplate(unsigned short valNDim, unsigned short valNVar, CConfig *config) :
                      CNumerics(valNDim, valNVar, config) {

}

CConvectiveTemplate::~CConvectiveTemplate() = default;

void CConvectiveTemplate::ComputeResidual(su2double *residual, su2double **jacobianI,
                                           su2double **jacobianJ, CConfig *config) {

}

CViscousTemplate::CViscousTemplate(unsigned short valNDim, unsigned short valNVar, CConfig *config) :
                   CNumerics(valNDim, valNVar, config) {

}

CViscousTemplate::~CViscousTemplate() = default;

void CViscousTemplate::ComputeResidual(su2double *residual, su2double **jacobianI,
                                        su2double **jacobianJ, CConfig *config) {

}


CSourceTemplate::CSourceTemplate(unsigned short valNDim, unsigned short valNVar, CConfig *config) :
                  CNumerics(valNDim, valNVar, config) {

}

CSourceTemplate::~CSourceTemplate() = default;

void CSourceTemplate::ComputeResidual(su2double *residual, su2double **jacobianI, CConfig *config) {

}
