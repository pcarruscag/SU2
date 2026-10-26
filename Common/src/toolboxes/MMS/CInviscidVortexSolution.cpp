/*!
 * \file CInviscidVortexSolution.cpp
 * \brief Implementations of the member functions of CInviscidVortexSolution.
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

#include "../../../include/toolboxes/MMS/CInviscidVortexSolution.hpp"

CInviscidVortexSolution::CInviscidVortexSolution() : CVerificationSolution() {}

CInviscidVortexSolution::CInviscidVortexSolution(unsigned short valNDim, unsigned short valNvar, unsigned short iMesh,
                                                 CConfig* config)
    : CVerificationSolution(valNDim, valNvar, iMesh, config) {
  /*--- Write a message that the solution is initialized for the
   inviscid vortex test case. ---*/
  if ((rank == MASTER_NODE) && (iMesh == MESH_0)) {
    cout << endl;
    cout << "Warning: Fluid properties and solution are being " << endl;
    cout << "         initialized for the inviscid vortex case!!!" << endl;
    cout << endl << flush;
  }

  /*--- Store the inviscid vortex specific parameters here. ---*/
  x0Vortex = -0.5;  // Initial x-coordinate of the vortex center.
  y0Vortex = 0.0;   // Initial y-coordinate of the vortex center.
  rVortex = 0.1;    // Radius of the vortex.
  epsVortex = 1.0;  // Strength of the vortex.

  /* Get the Mach number and advection angle (in degrees). */
  machVortex = config->GetMach();
  thetaVortex = config->GetAoA();

  /*--- Useful coefficients in which Gamma is present. ---*/
  gamma = config->GetGamma();
  gm1 = gamma - 1.0;
  ovGm1 = 1.0 / gm1;
  gamOvGm1 = ovGm1 * gamma;

  /*--- Perform some sanity and error checks for this solution here. ---*/
  if ((config->GetTimeMarching() != TimeMarching::TIME_STEPPING) &&
      (config->GetTimeMarching() != TimeMarching::DT_STEPPING_1ST) &&
      (config->GetTimeMarching() != TimeMarching::DT_STEPPING_2ND))
    SU2_MPI::Error("Unsteady mode must be selected for the inviscid vortex", CURRENT_FUNCTION);

  if (kindSolver != MainSolver::EULER && kindSolver != MainSolver::NAVIER_STOKES && kindSolver != MainSolver::RANS &&
      kindSolver != MainSolver::FEM_EULER && kindSolver != MainSolver::FEM_NAVIER_STOKES &&
      kindSolver != MainSolver::FEM_RANS && kindSolver != MainSolver::FEM_LES)
    SU2_MPI::Error("Compressible flow equations must be selected for the inviscid vortex", CURRENT_FUNCTION);

  if ((kindSolver != MainSolver::EULER) && (kindSolver != MainSolver::FEM_EULER))
    SU2_MPI::Error("Euler equations must be selected for the inviscid vortex", CURRENT_FUNCTION);

  if ((config->GetKindFluidModel() != STANDARD_AIR) && (config->GetKindFluidModel() != IDEAL_GAS))
    SU2_MPI::Error("Standard air or ideal gas must be selected for the inviscid vortex", CURRENT_FUNCTION);

  if (fabs(config->GetPressureFreeStreamND() - 1.0) > 1.e-8)
    SU2_MPI::Error("Free-stream pressure must be 1.0 for the inviscid vortex", CURRENT_FUNCTION);

  if (fabs(config->GetDensityFreeStreamND() - 1.0) > 1.e-8)
    SU2_MPI::Error("Free-stream density must be 1.0 for the inviscid vortex", CURRENT_FUNCTION);
}

CInviscidVortexSolution::~CInviscidVortexSolution() = default;

void CInviscidVortexSolution::GetBCState(const su2double* coords, const su2double t, su2double* solution) const {
  /*--- For the case that the inviscid vortex is run with boundary
        conditions (other possibility is with periodic conditions),
        the exact solution is prescribed on the boundaries. ---*/
  GetSolution(coords, t, solution);
}

void CInviscidVortexSolution::GetSolution(const su2double* coords, const su2double t, su2double* solution) const {
  /* Compute the free stream velocities in x- and y-direction. */
  const su2double velInf = machVortex * sqrt(gamma);
  const su2double uInf = velInf * cos(thetaVortex * PI_NUMBER / 180.0);
  const su2double vInf = velInf * sin(thetaVortex * PI_NUMBER / 180.0);

  /* Compute the coordinates relative to the center of the vortex. */
  const su2double dx = coords[0] - (x0Vortex + t * uInf);
  const su2double dy = coords[1] - (y0Vortex + t * vInf);

  /* Compute the components of the velocity. */
  su2double f = 1.0 - (dx * dx + dy * dy) / (rVortex * rVortex);
  su2double t1 = epsVortex * dy * exp(0.5 * f) / (2.0 * PI_NUMBER * rVortex);
  su2double u = uInf - velInf * t1;

  t1 = epsVortex * dx * exp(0.5 * f) / (2.0 * PI_NUMBER * rVortex);
  su2double v = vInf + velInf * t1;

  /* Compute the density and the pressure. */
  t1 = 1.0 - epsVortex * epsVortex * gm1 * machVortex * machVortex * exp(f) / (8.0 * PI_NUMBER * PI_NUMBER);

  su2double rho = pow(t1, ovGm1);
  su2double p = pow(t1, gamOvGm1);

  /* Compute the conservative variables. Note that both 2D and 3D
     cases are treated correctly. */
  solution[0] = rho;
  solution[1] = rho * u;
  solution[2] = rho * v;
  solution[3] = 0.0;
  solution[nVar - 1] = p * ovGm1 + 0.5 * rho * (u * u + v * v);
}
