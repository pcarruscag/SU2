/*!
 * \file CMMSIncNSSolution.cpp
 * \brief Implementations of the member functions of CMMSIncNSSolution.
 * \author T. Economon, E. van der Weide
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

#include "../../../include/toolboxes/MMS/CMMSIncNSSolution.hpp"

CMMSIncNSSolution::CMMSIncNSSolution() : CVerificationSolution() {}

CMMSIncNSSolution::CMMSIncNSSolution(unsigned short valNDim, unsigned short valNvar, unsigned short iMesh,
                                     CConfig* config)
    : CVerificationSolution(valNDim, valNvar, iMesh, config) {
  /*--- Write a message that the solution is initialized for the manufactured
   solution for the incompressible Navier-Stokes equations. ---*/
  if ((rank == MASTER_NODE) && (iMesh == MESH_0)) {
    cout << endl;
    cout << "Warning: Fluid properties and solution are being " << endl;
    cout << "         initialized for the manufactured solution " << endl;
    cout << "         of the incompressible Navier-Stokes equations!!!" << endl;
    cout << endl << flush;
  }

  /*--- Coefficients, needed to determine the solution. ---*/
  viscosity = config->GetViscosityFreeStreamND();
  density = config->GetDensityFreeStreamND();
  temperature = config->GetTemperatureFreeStreamND();

  /*--- Constants, which describe this manufactured solution. This is a
   viscous solution where the primitive variables vary as a combination
   of sine and cosine functions. The solution is from Salari K, and
   Knupp P, "Code verification by the method of manufactured solutions,"
   SAND 2000-1444, Sandia National Laboratories, Albuquerque, NM, 2000. ---*/

  p0 = 1.0;
  u0 = 1.0;
  v0 = 1.0;
  epsilon = 0.001;

  /*--- Perform some sanity and error checks for this solution here. ---*/
  if (config->GetTimeMarching() != TimeMarching::STEADY)
    SU2_MPI::Error("Steady mode must be selected for the MMS incompressible NS case", CURRENT_FUNCTION);

  if (kindSolver != MainSolver::INC_EULER && kindSolver != MainSolver::INC_NAVIER_STOKES &&
      kindSolver != MainSolver::INC_RANS)
    SU2_MPI::Error("Incompressible flow equations must be selected for the MMS incompressible NS case",
                   CURRENT_FUNCTION);

  if (kindSolver != MainSolver::INC_NAVIER_STOKES)
    SU2_MPI::Error("Navier Stokes equations must be selected for the MMS incompressible NS case", CURRENT_FUNCTION);

  if (config->GetKindFluidModel() != CONSTANT_DENSITY)
    SU2_MPI::Error("Constant density fluid model must be selected for the MMS incompressible NS case",
                   CURRENT_FUNCTION);

  if (config->GetKindViscosityModel() != VISCOSITYMODEL::CONSTANT)
    SU2_MPI::Error("Constant viscosity must be selected for the MMS incompressible NS case", CURRENT_FUNCTION);

  if (config->GetEnergyEquation())
    SU2_MPI::Error("Energy equation must be disabled (isothermal) for the MMS incompressible NS case",
                   CURRENT_FUNCTION);
}

CMMSIncNSSolution::~CMMSIncNSSolution() = default;

void CMMSIncNSSolution::GetBCState(const su2double* coords, const su2double t, su2double* solution) const {
  /*--- The exact solution is prescribed on the boundaries. ---*/
  GetSolution(coords, t, solution);
}

void CMMSIncNSSolution::GetSolution(const su2double* coords, const su2double t, su2double* solution) const {
  /* Easier storage of the x- and y-coordinates. */
  const su2double x = coords[0];
  const su2double y = coords[1];

  /* Compute the primitives from the defined solution. */
  const su2double u = u0 * (sin(x * x + y * y) + epsilon);
  const su2double v = v0 * (cos(x * x + y * y) + epsilon);
  const su2double p = p0 * (sin(x * x + y * y) + 2.0);

  /* For the incompressible solver, we return the primitive variables
   directly, as they are used for the working variables in the solver.
   Note that the implementation below is valid for both 2D and 3D. */
  solution[0] = p;
  solution[1] = u;
  solution[2] = v;
  solution[3] = 0.0;
  solution[nVar - 1] = temperature;
}

void CMMSIncNSSolution::GetMMSSourceTerm(const su2double* coords, const su2double t, su2double* source) const {
  /*--- Easier storage of the x- and y-coordinates. ---*/
  const su2double x = coords[0];
  const su2double y = coords[1];

  /*--- The expressions for the source terms are generated
   automatically by the sympy package in python.---*/
  source[0] = 2 * density * (u0 * x * cos(pow(x, 2) + pow(y, 2)) - v0 * y * sin(pow(x, 2) + pow(y, 2)));
  source[1] = 4 * density * pow(u0, 2) * x * (epsilon + sin(pow(x, 2) + pow(y, 2))) * cos(pow(x, 2) + pow(y, 2)) -
              2 * density * u0 * v0 * y * (epsilon + sin(pow(x, 2) + pow(y, 2))) * sin(pow(x, 2) + pow(y, 2)) +
              2 * density * u0 * v0 * y * (epsilon + cos(pow(x, 2) + pow(y, 2))) * cos(pow(x, 2) + pow(y, 2)) +
              2 * p0 * x * cos(pow(x, 2) + pow(y, 2)) -
              0.666666666666667 * viscosity *
                  (-8.0 * u0 * pow(x, 2) * sin(pow(x, 2) + pow(y, 2)) + 4.0 * u0 * cos(pow(x, 2) + pow(y, 2)) +
                   4 * v0 * x * y * cos(pow(x, 2) + pow(y, 2))) +
              2 * viscosity *
                  (2 * u0 * pow(y, 2) * sin(pow(x, 2) + pow(y, 2)) - u0 * cos(pow(x, 2) + pow(y, 2)) +
                   2 * v0 * x * y * cos(pow(x, 2) + pow(y, 2)));
  source[2] = -2 * density * u0 * v0 * x * (epsilon + sin(pow(x, 2) + pow(y, 2))) * sin(pow(x, 2) + pow(y, 2)) +
              2 * density * u0 * v0 * x * (epsilon + cos(pow(x, 2) + pow(y, 2))) * cos(pow(x, 2) + pow(y, 2)) -
              4 * density * pow(v0, 2) * y * (epsilon + cos(pow(x, 2) + pow(y, 2))) * sin(pow(x, 2) + pow(y, 2)) +
              2 * p0 * y * cos(pow(x, 2) + pow(y, 2)) +
              0.666666666666667 * viscosity *
                  (-4 * u0 * x * y * sin(pow(x, 2) + pow(y, 2)) + 8.0 * v0 * pow(y, 2) * cos(pow(x, 2) + pow(y, 2)) +
                   4.0 * v0 * sin(pow(x, 2) + pow(y, 2))) +
              2 * viscosity *
                  (2 * u0 * x * y * sin(pow(x, 2) + pow(y, 2)) + 2 * v0 * pow(x, 2) * cos(pow(x, 2) + pow(y, 2)) +
                   v0 * sin(pow(x, 2) + pow(y, 2)));
  source[3] = 0.0;
  source[nVar - 1] = 0.0;
}

bool CMMSIncNSSolution::IsManufacturedSolution() const { return true; }
