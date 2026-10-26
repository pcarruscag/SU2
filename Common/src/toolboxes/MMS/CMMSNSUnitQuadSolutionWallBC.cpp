/*!
 * \file CMMSNSUnitQuadSolutionWallBC.cpp
 * \brief Implementations of the member functions of CMMSNSUnitQuadSolutionWallBC.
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

#include "../../../include/toolboxes/MMS/CMMSNSUnitQuadSolutionWallBC.hpp"

CMMSNSUnitQuadSolutionWallBC::CMMSNSUnitQuadSolutionWallBC() : CVerificationSolution() {}

CMMSNSUnitQuadSolutionWallBC::CMMSNSUnitQuadSolutionWallBC(unsigned short valNDim, unsigned short valNvar,
                                                           unsigned short iMesh, CConfig* config)
    : CVerificationSolution(valNDim, valNvar, iMesh, config) {
  /*--- Write a message that the solution is initialized for the manufactured
   solution for the Navier-Stokes equations on a unit quad with no-slip
   wall boundary conditions. ---*/
  if ((rank == MASTER_NODE) && (iMesh == MESH_0)) {
    cout << endl;
    cout << "Warning: Fluid properties and solution are being " << endl;
    cout << "         initialized for the manufactured solution " << endl;
    cout << "         of the Navier-Stokes equations on a unit quad" << endl;
    cout << "         with no-slip wall boundary conditions!!!" << endl;
    cout << endl << flush;
  }

  /*--- Coefficients, needed to determine the solution. ---*/
  const su2double prandtl = config->GetPrandtlLam();

  rGas = config->GetGasConstant();
  gamma = config->GetGamma();
  viscosity = config->GetMuConstant();
  conductivity = viscosity * gamma * rGas / (prandtl * (gamma - 1.0));

  /*--- Initialize TWall to the default value of 300 K (in case the outer wall
        is not modelled as an isothermal wall) and try to retrieve the wall
        temperature from the boundary conditions. ---*/
  tWall = 300.0;
  for (unsigned short iMarker = 0; iMarker < config->GetnMarkerAll(); iMarker++) {
    if (config->GetMarkerAllKindBC(iMarker) == ISOTHERMAL) {
      const string markerTag = config->GetMarkerAllTagBound(iMarker);
      tWall = config->GetIsothermalTemperature(markerTag);
    }
  }

  /*--- Get the reference values for pressure, density and velocity. ---*/
  pressureRef = config->GetPressureRef();
  densityRef = config->GetDensityRef();
  velocityRef = config->GetVelocityRef();

  /*--- The constants for the density and velocities. ---*/
  rho0 = 1.25;
  u0 = 135.78;
  v0 = -67.61;

  /*--- The constants for the temperature solution. ---*/
  aT1 = 1.05;
  aT2 = -0.85;

  /*--- Perform some sanity and error checks for this solution here. ---*/
  if (config->GetTimeMarching() != TimeMarching::STEADY)
    SU2_MPI::Error("Steady mode must be selected for the MMS NS Unit Quad case with wall BCs.", CURRENT_FUNCTION);

  if (kindSolver != MainSolver::EULER && kindSolver != MainSolver::NAVIER_STOKES && kindSolver != MainSolver::RANS &&
      kindSolver != MainSolver::FEM_EULER && kindSolver != MainSolver::FEM_NAVIER_STOKES &&
      kindSolver != MainSolver::FEM_RANS && kindSolver != MainSolver::FEM_LES)
    SU2_MPI::Error("Compressible flow equations must be selected for the MMS NS Unit Quad case with wall BCs.",
                   CURRENT_FUNCTION);

  if ((kindSolver != MainSolver::NAVIER_STOKES) && (kindSolver != MainSolver::FEM_NAVIER_STOKES))
    SU2_MPI::Error("Navier Stokes equations must be selected for the MMS NS Unit Quad case with wall BCs.",
                   CURRENT_FUNCTION);

  if ((config->GetKindFluidModel() != STANDARD_AIR) && (config->GetKindFluidModel() != IDEAL_GAS))
    SU2_MPI::Error("Standard air or ideal gas must be selected for the MMS NS Unit Quad case with wall BCs.",
                   CURRENT_FUNCTION);

  if (config->GetKindViscosityModel() != VISCOSITYMODEL::CONSTANT)
    SU2_MPI::Error("Sutherland must be selected for viscosity for the MMS NS Unit Quad case with wall BCs.",
                   CURRENT_FUNCTION);

  if (config->GetKindConductivityModel() != CONDUCTIVITYMODEL::CONSTANT_PRANDTL)
    SU2_MPI::Error("Constant Prandtl number must be selected for the MMS NS Unit Quad case with wall BCs.",
                   CURRENT_FUNCTION);
}

CMMSNSUnitQuadSolutionWallBC::~CMMSNSUnitQuadSolutionWallBC() = default;

void CMMSNSUnitQuadSolutionWallBC::GetBCState(const su2double* coords, const su2double t, su2double* solution) const {
  /*--- The exact solution is prescribed on the boundaries. ---*/
  GetSolution(coords, t, solution);
}

void CMMSNSUnitQuadSolutionWallBC::GetSolution(const su2double* coords, const su2double valT,
                                               su2double* solution) const {
  /* Easier storage of the y-coordinate. */
  const su2double y = coords[1];

  /* Determine the dimensional solution for the temperature. */
  const su2double pi = PI_NUMBER;
  const su2double fact = y * y / (aT1 + aT2);

  su2double t = 0.25 * tWall * (3.0 + fact * (aT1 * cos(pi * (y - 1.0)) + aT2 * cos(pi * (y - 1.0) * 2.0)));

  /* Determine the dimensional solution for the velocities. */
  su2double u = u0 * y * (1.0 - y) * 4.0;
  su2double v = v0 * y * (1.0 - y) * 4.0;

  /* Compute the pressure from the density and temperature. */
  su2double rho = rho0;
  su2double p = rho * rGas * t;

  /* Determine the non-dimensional solution. */
  rho /= densityRef;
  p /= pressureRef;
  u /= velocityRef;
  v /= velocityRef;

  /* Compute the conservative variables from the primitive ones.
     Note that the implementation below is valid for both 2D and 3D. */
  solution[0] = rho;
  solution[1] = rho * u;
  solution[2] = rho * v;
  solution[3] = 0.0;
  solution[nDim + 1] = p / (gamma - 1.0) + 0.5 * rho * (u * u + v * v);
}

void CMMSNSUnitQuadSolutionWallBC::GetMMSSourceTerm(const su2double* coords, const su2double t,
                                                    su2double* source) const {
  /*--- Abbreviate pi and the y-coordinate. ---*/
  const su2double pi = PI_NUMBER;
  const su2double y = coords[1];

  /*--- The source code for the source terms is generated in Maple.
        See the file CMMSNSUnitQuadSolutionWallBC.mw in the directory
        CreateMMSSourceTerms for the details how to do this. ---*/
  const su2double t1 = (v0 * rho0);
  const su2double t2 = 1.0 - y;
  const su2double t6 = rho0 * u0;
  const su2double t7 = t2 * t2;
  const su2double t8 = t7 * y;
  const su2double t12 = y * y;
  const su2double t13 = t2 * t12;
  const su2double t20 = (v0 * v0);
  const su2double t21 = (t20 * rho0);
  const su2double t26 = rho0 * rGas;
  const su2double t27 = aT1 + aT2;
  const su2double t28 = 1.0 / t27;
  const su2double t30 = -t2 * pi;
  const su2double t31 = cos(t30);
  const su2double t32 = t31 * aT1;
  const su2double t33 = 2.0 * t30;
  const su2double t34 = cos(t33);
  const su2double t36 = t34 * aT2 + t32;
  const su2double t39 = t28 * t12;
  const su2double t41 = sin(t30);
  const su2double t42 = t41 * pi * aT1;
  const su2double t43 = pi * aT2;
  const su2double t44 = sin(t33);
  const su2double t50 = (0.2e1 * t36 * t28 * y + (-0.2e1 * t44 * t43 - t42) * t39) * tWall;
  const su2double t52 = t50 * t26 / 0.4e1;
  const su2double t57 = 1.0 / (gamma - 1.0);
  const su2double t61 = (u0 * u0);
  const su2double t62 = y * t61;
  const su2double t64 = t12 * t61;
  const su2double t66 = y * t20;
  const su2double t68 = t12 * t20;
  const su2double t75 = t2 * y;
  const su2double t80 = (t36 * t39 + 0.3e1) * tWall;
  const su2double t92 = v0 * (t57 * t80 * t26 / 0.4e1 + (8 * (t7 * t64 + t7 * t68) * rho0) + t80 * t26 / 0.4e1);
  const su2double t97 = t41 * t31;
  const su2double t102 = aT1 * y;
  const su2double t104 = t31 * t31;
  const su2double t111 = 0.1e1 / t27 / 0.4e1;
  const su2double t115 = pi * pi;
  const su2double t116 = t41 * t41;
  const su2double t118 = aT2 * y;
  const su2double t138 = viscosity * (-8.0 * y + 4.0);
  const su2double t149 = viscosity * (2.0 * y - 1.0);
  const su2double t155 =
      0.4e1 * t75 * v0 *
          (t57 * t50 * t26 / 0.4e1 + (16.0 * (-t2 * t64 - t2 * t68 + t7 * t62 + t7 * t66) * rho0) + t52) +
      0.4e1 * t2 * t92 - 0.4e1 * y * t92 -
      conductivity * t111 *
          (-t102 * pi * t41 - 0.4e1 * y * t43 * t97 + 0.4e1 * t104 * aT2 - 0.2e1 * aT2 + 0.2e1 * t32) * tWall -
      conductivity * t111 *
          (-t102 * t31 * t115 - 0.4e1 * t118 * t115 * t104 + 0.4e1 * t118 * t116 * t115 - 0.12e2 * t43 * t97 -
           0.3e1 * t42) *
          tWall * y +
      (32.0 * t75 * t61 * viscosity) - (4.0 * t2 * t61 * t138) + (4.0 * t62 * t138) +
      0.128e3 / 0.3e1 * t75 * t20 * viscosity + 0.64e2 / 0.3e1 * t2 * t20 * t149 - 0.64e2 / 0.3e1 * t66 * t149;

  /*--- Set the source term, which is valid for both 2D and 3D cases.
        Note the scaling for the correct non-dimensionalization. ---*/
  source[0] = 4.0 * t2 * t1 - 4.0 * y * t1;
  source[1] = (-0.32e2 * v0 * t13 * t6 + 0.32e2 * v0 * t8 * t6 + (8.0 * viscosity * u0));
  source[2] = ((32.0 * t8 * t21) - (32.0 * t13 * t21) + t52 + 0.32e2 / 0.3e1 * viscosity * v0);
  source[3] = 0.0;
  source[nDim + 1] = t155;

  source[0] /= densityRef * velocityRef;
  source[1] /= pressureRef;
  source[2] /= pressureRef;
  source[nDim + 1] /= velocityRef * pressureRef;
}

bool CMMSNSUnitQuadSolutionWallBC::IsManufacturedSolution() const { return true; }
