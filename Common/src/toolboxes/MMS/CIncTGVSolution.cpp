/*!
 * \file CIncTGVSolution.cpp
 * \brief Implementations of the member functions of CIncTGVSolution.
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

#include "../../../include/toolboxes/MMS/CIncTGVSolution.hpp"

CIncTGVSolution::CIncTGVSolution() : CVerificationSolution() {}

CIncTGVSolution::CIncTGVSolution(unsigned short valNDim, unsigned short valNvar, unsigned short iMesh, CConfig* config)
    : CVerificationSolution(valNDim, valNvar, iMesh, config) {
  /*--- Disable this solution for now, as it has not been tested. ---*/

  SU2_MPI::Error("CIncTGVSolution not yet fully implemented/tested.", CURRENT_FUNCTION);

  /*--- Write a message that the solution is initialized for the
   Taylor-Green vortex test case. ---*/

  if ((rank == MASTER_NODE) && (iMesh == MESH_0)) {
    cout << endl;
    cout << "Warning: Fluid properties and solution are being " << endl;
    cout << "         initialized for the incompressible Taylor-Green vortex case!!!" << endl;
    cout << endl << flush;
  }

  /*--- Store TGV specific parameters here. ---*/

  tgvLength = 1.0;
  tgvVelocity = 1.0;
  tgvDensity = config->GetDensityFreeStreamND();
  tgvViscosity = config->GetViscosityFreeStreamND();

  /*--- We keep a copy of the freestream temperature just to be safe
   when we set the solution, even though this is an isothermal case. ---*/

  temperature = config->GetTemperatureFreeStreamND();

  /*--- Perform some sanity and error checks for this solution here. ---*/

  if ((config->GetTimeMarching() != TimeMarching::TIME_STEPPING) &&
      (config->GetTimeMarching() != TimeMarching::DT_STEPPING_1ST) &&
      (config->GetTimeMarching() != TimeMarching::DT_STEPPING_2ND))
    SU2_MPI::Error("Unsteady mode must be selected for the incompressible Taylor Green Vortex", CURRENT_FUNCTION);

  if (kindSolver != MainSolver::INC_EULER && kindSolver != MainSolver::INC_NAVIER_STOKES &&
      kindSolver != MainSolver::INC_RANS)
    SU2_MPI::Error("Incompressible flow equations must be selected for the incompressible Taylor Green Vortex",
                   CURRENT_FUNCTION);

  if (kindSolver != MainSolver::INC_NAVIER_STOKES)
    SU2_MPI::Error("Navier Stokes equations must be selected for the incompressible Taylor Green Vortex",
                   CURRENT_FUNCTION);

  if (config->GetKindFluidModel() != CONSTANT_DENSITY)
    SU2_MPI::Error("Constant density fluid model must be selected for the incompressible Taylor Green Vortex",
                   CURRENT_FUNCTION);

  if (config->GetKindViscosityModel() != VISCOSITYMODEL::CONSTANT)
    SU2_MPI::Error("Constant viscosity must be selected for the incompressible Taylor Green Vortex", CURRENT_FUNCTION);

  if (config->GetEnergyEquation())
    SU2_MPI::Error("Energy equation must be disabled (isothermal) for the incompressible Taylor Green Vortex",
                   CURRENT_FUNCTION);

  if (nDim != 2) SU2_MPI::Error("2D calculation required for the incompressible Taylor Green Vortex", CURRENT_FUNCTION);
}

CIncTGVSolution::~CIncTGVSolution() = default;

void CIncTGVSolution::GetBCState(const su2double* coords, const su2double t, su2double* solution) const {
  /*--- The exact solution is prescribed on the boundaries. ---*/
  GetSolution(coords, t, solution);
}

void CIncTGVSolution::GetSolution(const su2double* coords, const su2double t, su2double* solution) const {
  /* The exact solution is set for the incompressible Taylor-Green
   vortex case. This is the classic solution from the original work
   of Taylor and Green for the specific 2D situation where the
   exact solution can be derived for an incompressible flow. */

  /* Store the termporal term more easily (Taylor expansion). */
  su2double f = 1.0 - 2.0 * (tgvViscosity / tgvDensity) * t;

  /* Compute the primitive variables. */
  su2double u = tgvVelocity * f * (sin(coords[0] / tgvLength) * cos(coords[1] / tgvLength));
  su2double v = -tgvVelocity * f * (cos(coords[0] / tgvLength) * sin(coords[1] / tgvLength));

  su2double b = (cos(2.0 * coords[0] / tgvLength) + cos(2.0 * coords[1] / tgvLength));
  su2double p = -(tgvDensity / 4.0) * b * f * f;

  /* Compute the conservative variables. Note that both 2D and 3D
   cases are treated correctly. */
  solution[0] = p;
  solution[1] = u;
  solution[2] = v;
  solution[nVar - 1] = temperature;
}
