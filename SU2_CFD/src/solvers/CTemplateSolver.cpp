/*!
 * \file CTemplateSolver.cpp
 * \brief Subroutines to be implemented for any new solvers
 * \author F. Palacios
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


#include "../../include/solvers/CTemplateSolver.hpp"

CTemplateSolver::CTemplateSolver() : CSolver() { }

CTemplateSolver::CTemplateSolver(CGeometry *geometry, CConfig *config) : CSolver() { }

CTemplateSolver::~CTemplateSolver() = default;

void CTemplateSolver::Preprocessing(CGeometry *geometry, CSolver **solverContainer, CConfig *config, unsigned short iMesh, unsigned short iRKStep, unsigned short runTimeEqSystem, bool output) { }

void CTemplateSolver::SetTimeStep(CGeometry *geometry, CSolver **solverContainer, CConfig *config, unsigned short iMesh, unsigned long iteration) { }

void CTemplateSolver::CenteredResidual(CGeometry *geometry, CSolver **solverContainer, CNumerics **numericsContainer,
                                         CConfig *config, unsigned short iMesh, unsigned short iRKStep) { }

void CTemplateSolver::UpwindResidual(CGeometry *geometry, CSolver **solverContainer, CNumerics **numericsContainer,
                                        CConfig *config, unsigned short iMesh) { }

void CTemplateSolver::SourceResidual(CGeometry *geometry, CSolver **solverContainer,
                                      CNumerics **numericsContainer, CConfig *config, unsigned short iMesh) { }

void CTemplateSolver::SourceTemplate(CGeometry *geometry, CSolver **solverContainer, CNumerics *numerics,
                                                 CConfig *config, unsigned short iMesh) { }

void CTemplateSolver::BCEulerWall(CGeometry      *geometry,
                                    CSolver        **solverContainer,
                                    CNumerics      *convNumerics,
                                    CNumerics      *viscNumerics,
                                    CConfig        *config,
                                    unsigned short marker) { }

void CTemplateSolver::BCHeatFluxWall(CGeometry *geometry, CSolver **solverContainer, CNumerics *convNumerics, CNumerics *viscNumerics, CConfig *config, unsigned short marker) { }

void CTemplateSolver::BCFarField(CGeometry *geometry, CSolver **solverContainer, CNumerics *convNumerics, CNumerics *viscNumerics, CConfig *config,
                                     unsigned short marker) { }

void CTemplateSolver::BCInlet(CGeometry *geometry, CSolver **solverContainer, CNumerics *convNumerics, CNumerics *viscNumerics, CConfig *config,
                                 unsigned short marker) { }

void CTemplateSolver::BCOutlet(CGeometry *geometry, CSolver **solverContainer, CNumerics *convNumerics, CNumerics *viscNumerics, CConfig *config,
                                  unsigned short marker) { }

void CTemplateSolver::BCSymPlane(CGeometry      *geometry,
                                   CSolver        **solverContainer,
                                   CNumerics      *convNumerics,
                                   CNumerics      *viscNumerics,
                                   CConfig        *config,
                                   unsigned short marker) { }

void CTemplateSolver::BCCustom(CGeometry *geometry, CSolver **solverContainer, CNumerics *convNumerics, CNumerics *viscNumerics, CConfig *config, unsigned short marker) { }

void CTemplateSolver::ExplicitRKIteration(CGeometry *geometry, CSolver **solverContainer,
                                             CConfig *config, unsigned short iRKStep) { }

void CTemplateSolver::ExplicitEulerIteration(CGeometry *geometry, CSolver **solverContainer, CConfig *config) { }

void CTemplateSolver::ImplicitEulerIteration(CGeometry *geometry, CSolver **solverContainer, CConfig *config) { }
