/*!
 * \file CMMSNSUnitQuadSolution.cpp
 * \brief Implementations of the member functions of CMMSNSUnitQuadSolution.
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

#include "../../../include/toolboxes/MMS/CMMSNSUnitQuadSolution.hpp"

CMMSNSUnitQuadSolution::CMMSNSUnitQuadSolution() : CVerificationSolution() {}

CMMSNSUnitQuadSolution::CMMSNSUnitQuadSolution(unsigned short valNDim, unsigned short valNvar, unsigned short iMesh,
                                               CConfig* config)
    : CVerificationSolution(valNDim, valNvar, iMesh, config) {
  /*--- Write a message that the solution is initialized for the manufactured
   solution for the Navier-Stokes equations on a unit quad. ---*/
  if ((rank == MASTER_NODE) && (iMesh == MESH_0)) {
    cout << endl;
    cout << "Warning: Fluid properties and solution are being " << endl;
    cout << "         initialized for the manufactured solution " << endl;
    cout << "         of the Navier-Stokes equations on a unit quad!!!" << endl;
    cout << endl << flush;
  }

  /*--- Coefficients, needed to determine the solution. ---*/
  const su2double prandtl = config->GetPrandtlLam();

  rGas = config->GetGasConstantND();
  gamma = config->GetGamma();
  viscosity = config->GetMuConstantND();
  conductivity = viscosity * gamma * rGas / (prandtl * (gamma - 1.0));

  /*--- Constants, which describe this manufactured solution. This is a viscous
        solution on the unit quad, where the primitive variables vary as a
        combination of sine and cosine functions. The unit quad is probably not
        necessary, and an arbitrary domain should work as well. ---*/
  l = 1.0;
  aPx = 1.0;
  aPxy = 0.75;
  aPy = 1.25;
  aRhox = 0.75;
  aRhoxy = 1.25;
  aRhoy = 1.0;
  aUx = 1.6666666667;
  aUxy = 0.6;
  aUy = 1.5;
  aVx = 1.5;
  aVxy = 0.9;
  aVy = 1.0;
  p0 = 100000.0;
  pX = -30000.0;
  pXy = -25000.0;
  pY = 20000.0;
  rho0 = 1.0;
  rhoX = 0.1;
  rhoXy = 0.08;
  rhoY = 0.15;
  u0 = 70.0;
  uX = 4.0;
  uXy = 7.0;
  uY = -12.0;
  v0 = 90.0;
  vX = -20.0;
  vXy = -11.0;
  vY = 4.0;

  /*--- Perform some sanity and error checks for this solution here. ---*/
  if (config->GetTimeMarching() != TimeMarching::STEADY)
    SU2_MPI::Error("Steady mode must be selected for the MMS NS Unit Quad case", CURRENT_FUNCTION);

  if (kindSolver != MainSolver::EULER && kindSolver != MainSolver::NAVIER_STOKES && kindSolver != MainSolver::RANS &&
      kindSolver != MainSolver::FEM_EULER && kindSolver != MainSolver::FEM_NAVIER_STOKES &&
      kindSolver != MainSolver::FEM_RANS && kindSolver != MainSolver::FEM_LES)
    SU2_MPI::Error("Compressible flow equations must be selected for the MMS NS Unit Quad case", CURRENT_FUNCTION);

  if ((kindSolver != MainSolver::NAVIER_STOKES) && (kindSolver != MainSolver::FEM_NAVIER_STOKES))
    SU2_MPI::Error("Navier Stokes equations must be selected for the MMS NS Unit Quad case", CURRENT_FUNCTION);

  if ((config->GetKindFluidModel() != STANDARD_AIR) && (config->GetKindFluidModel() != IDEAL_GAS))
    SU2_MPI::Error("Standard air or ideal gas must be selected for the MMS NS Unit Quad case", CURRENT_FUNCTION);

  if (config->GetKindViscosityModel() != VISCOSITYMODEL::CONSTANT)
    SU2_MPI::Error("Constant viscosity must be selected for the MMS NS Unit Quad case", CURRENT_FUNCTION);

  if (config->GetKindConductivityModel() != CONDUCTIVITYMODEL::CONSTANT_PRANDTL)
    SU2_MPI::Error("Constant Prandtl number must be selected for the MMS NS Unit Quad case", CURRENT_FUNCTION);
}

CMMSNSUnitQuadSolution::~CMMSNSUnitQuadSolution() = default;

void CMMSNSUnitQuadSolution::GetBCState(const su2double* coords, const su2double t, su2double* solution) const {
  /*--- The exact solution is prescribed on the boundaries. ---*/
  GetSolution(coords, t, solution);
}

void CMMSNSUnitQuadSolution::GetSolution(const su2double* coords, const su2double t, su2double* solution) const {
  /* Easier storage of the x- and y-coordinates. */
  const su2double x = coords[0];
  const su2double y = coords[1];

  /* Determine the solution for the density, velocity
     components and pressure. */
  const su2double lInv = 1.0 / l;
  const su2double piLInv = PI_NUMBER * lInv;
  const su2double piL2Inv = piLInv * lInv;

  const su2double rho =
      rho0 + rhoX * sin(aRhox * piLInv * x) + rhoY * cos(aRhoy * piLInv * y) + rhoXy * cos(aRhoxy * piL2Inv * x * y);

  const su2double u = u0 + uX * sin(aUx * piLInv * x) + uY * cos(aUy * piLInv * y) + uXy * cos(aUxy * piL2Inv * x * y);

  const su2double v = v0 + vX * cos(aVx * piLInv * x) + vY * sin(aVy * piLInv * y) + vXy * cos(aVxy * piL2Inv * x * y);

  const su2double p = p0 + pX * cos(aPx * piLInv * x) + pY * sin(aPy * piLInv * y) + pXy * sin(aPxy * piL2Inv * x * y);

  /* Compute the conservative variables from the primitive ones.
     Note that the implementation below is valid for both 2D and 3D. */
  solution[0] = rho;
  solution[1] = rho * u;
  solution[2] = rho * v;
  solution[3] = 0.0;
  solution[nDim + 1] = p / (gamma - 1.0) + 0.5 * rho * (u * u + v * v);
}

void CMMSNSUnitQuadSolution::GetMMSSourceTerm(const su2double* coords, const su2double t, su2double* source) const {
  /*--- The source code for the source terms is generated in Maple.
        See the file CMMSNSUnitQuadSolution.mw in the directory
        CreateMMSSourceTerms for the details how to do this. ---*/
  const su2double pi = PI_NUMBER;
  const su2double fourThird = 4.0 / 3.0;
  const su2double x = coords[0];
  const su2double y = coords[1];

  const su2double t1 = rhoX * aRhox;
  const su2double t2 = 0.1e1 / l;
  const su2double t3 = t2 * pi;
  const su2double t4 = aRhox * pi;
  const su2double t5 = x * t2;
  const su2double t6 = t5 * t4;
  const su2double t7 = cos(t6);
  const su2double t10 = aRhoxy * rhoXy;
  const su2double t11 = pi * t10;
  const su2double t12 = l * l;
  const su2double t13 = 0.1e1 / t12;
  const su2double t14 = y * t13;
  const su2double t16 = x * t13;
  const su2double t17 = y * t16;
  const su2double t18 = t17 * aRhoxy * pi;
  const su2double t19 = sin(t18);
  const su2double t22 = t7 * t3 * t1 - t19 * t14 * t11;
  const su2double t24 = t5 * aUx * pi;
  const su2double t25 = sin(t24);
  const su2double t26 = t25 * uX;
  const su2double t28 = y * t2;
  const su2double t29 = t28 * aUy * pi;
  const su2double t30 = cos(t29);
  const su2double t31 = t30 * uY;
  const su2double t33 = t17 * aUxy * pi;
  const su2double t34 = cos(t33);
  const su2double t36 = t34 * uXy + t26 + t31 + u0;
  const su2double t37 = t36 * t22;
  const su2double t38 = sin(t6);
  const su2double t39 = t38 * rhoX;
  const su2double t40 = aRhoy * pi;
  const su2double t41 = t28 * t40;
  const su2double t42 = cos(t41);
  const su2double t43 = t42 * rhoY;
  const su2double t44 = cos(t18);
  const su2double t46 = t44 * rhoXy + rho0 + t39 + t43;
  const su2double t48 = cos(t24);
  const su2double t52 = uXy * aUxy * pi;
  const su2double t53 = sin(t33);
  const su2double t56 = t48 * t3 * uX * aUx - t53 * t14 * t52;
  const su2double t57 = t56 * t46;
  const su2double t58 = rhoY * aRhoy;
  const su2double t59 = sin(t41);
  const su2double t60 = t59 * t3;
  const su2double t64 = -t19 * t16 * t11 - t60 * t58;
  const su2double t66 = t5 * aVx * pi;
  const su2double t67 = cos(t66);
  const su2double t68 = t67 * vX;
  const su2double t70 = t28 * aVy * pi;
  const su2double t71 = sin(t70);
  const su2double t72 = t71 * vY;
  const su2double t74 = t17 * aVxy * pi;
  const su2double t75 = cos(t74);
  const su2double t77 = t75 * vXy + t68 + t72 + v0;
  const su2double t80 = cos(t70);
  const su2double t84 = vXy * aVxy * pi;
  const su2double t85 = sin(t74);
  const su2double t88 = t80 * t3 * vY * aVy - t85 * t16 * t84;
  const su2double t91 = t36 * t36;
  const su2double t93 = t36 * t46;
  const su2double t98 = t5 * aPx * pi;
  const su2double t99 = sin(t98);
  const su2double t101 = t99 * t3 * pX * aPx;
  const su2double t103 = pXy * aPxy * pi;
  const su2double t104 = aPxy * pi;
  const su2double t105 = t17 * t104;
  const su2double t106 = cos(t105);
  const su2double t107 = t106 * t14;
  const su2double t108 = t107 * t103;
  const su2double t109 = aUxy * aUxy;
  const su2double t111 = t13 * pi * t109;
  const su2double t112 = y * y;
  const su2double t116 = aVxy * aVxy;
  const su2double t118 = t13 * pi * t116;
  const su2double t120 = vXy * x;
  const su2double t122 = t120 * t75 * y * t118;
  const su2double t124 = aVxy * t85;
  const su2double t125 = vXy * t124;
  const su2double t127 = aUx * aUx;
  const su2double t131 = (-uXy * t34 * t112 * t111 + t122 / 0.2e1 + t125 / 0.2e1 - t26 * pi * t127) * pi;
  const su2double t132 = t13 * viscosity;
  const su2double t137 = uY * aUy;
  const su2double t138 = sin(t29);
  const su2double t143 = -t138 * t3 * t137 - t53 * t16 * t52;
  const su2double t147 = aUy * aUy;
  const su2double t150 = x * x;
  const su2double t161 =
      (-t13 * (uXy * t34 * t150 * t111 + t31 * pi * t147) * pi - t13 * (t122 + t125) * pi) * viscosity;
  const su2double t165 = vX * aVx;
  const su2double t166 = sin(t66);
  const su2double t171 = -t85 * t14 * t84 - t166 * t3 * t165;
  const su2double t174 = uXy * x;
  const su2double t176 = t174 * t34 * y * t111;
  const su2double t177 = aUxy * t53;
  const su2double t178 = uXy * t177;
  const su2double t182 = aVx * aVx;
  const su2double t192 =
      (-t13 * (t176 + t178) * pi - t13 * (vXy * t75 * t112 * t118 + t68 * pi * t182) * pi) * viscosity;
  const su2double t193 = t77 * t77;
  const su2double t200 = t28 * aPy * pi;
  const su2double t201 = cos(t200);
  const su2double t203 = t201 * t3 * pY * aPy;
  const su2double t204 = t106 * t16;
  const su2double t205 = t204 * t103;
  const su2double t210 = aVy * aVy;
  const su2double t215 = (0.2e1 * vXy * t75 * t150 * t118 + 0.2e1 * t72 * pi * t210 - t176 - t178) * pi;
  const su2double t219 = -t101 + t108;
  const su2double t221 = 1 / (gamma - 1);
  const su2double t223 = t91 + t193;
  const su2double t233 = cos(t98);
  const su2double t234 = t233 * pX;
  const su2double t235 = sin(t200);
  const su2double t236 = t235 * pY;
  const su2double t237 = sin(t105);
  const su2double t238 = t237 * pXy;
  const su2double t239 = p0 + t234 + t236 + t238;
  const su2double t243 = t221 * t239 + t223 * t46 / 0.2e1 + p0 + t234 + t236 + t238;
  const su2double t245 = aPx * aPx;
  const su2double t246 = pi * t245;
  const su2double t248 = aPxy * aPxy;
  const su2double t250 = pXy * t112 * t248;
  const su2double t251 = t13 * pi;
  const su2double t252 = t237 * t251;
  const su2double t258 = pX * t99;
  const su2double t260 = aPxy * y;
  const su2double t261 = t106 * pXy;
  const su2double t264 = (t258 * l * aPx - t261 * t260) * rhoXy;
  const su2double t267 = t19 * y * t251;
  const su2double t272 = aRhoxy * aRhoxy;
  const su2double t273 = t272 * rhoXy;
  const su2double t277 = t44 * t13 * pi * t239;
  const su2double t285 = t39 + t43 + rho0;
  const su2double t288 = t237 * t13 * pi * t285;
  const su2double t290 = aRhox * aRhox;
  const su2double t291 = t290 * rhoX;
  const su2double t296 = pXy * t7;
  const su2double t306 = t234 + t236 + p0;
  const su2double t308 = t38 * t3;
  const su2double t311 = t39 + rho0;
  const su2double t318 = t44 * t44;
  const su2double t319 = rhoXy * rhoXy;
  const su2double t321 = t285 * rhoXy;
  const su2double t324 = t42 * t42;
  const su2double t325 = rhoY * rhoY;
  const su2double t327 = t311 * rhoY;
  const su2double t330 = t7 * t7;
  const su2double t331 = rhoX * rhoX;
  const su2double t336 = rho0 * rho0;
  const su2double t337 = 0.2e1 * rhoX * rho0 * t38 + t319 * t318 + 0.2e1 * t44 * t321 + t325 * t324 +
                         0.2e1 * t42 * t327 - t331 * t330 + t331 + t336;
  const su2double t338 = 0.1e1 / t337;
  const su2double t340 = 0.1e1 / rGas;
  const su2double t341 = t340 * t13;
  const su2double t349 = t106 * t285 * pXy;
  const su2double t365 = t337 * t337;
  const su2double t366 = 0.1e1 / t365;
  const su2double t369 = aRhoxy * t319 * t44;
  const su2double t376 = aRhoxy * t321;
  const su2double t398 = uXy * y * t177;
  const su2double t399 = t120 * t124;
  const su2double t402 = aUx * uX * t48;
  const su2double t404 = aVy * vY * t80;
  const su2double t428 =
      (-t13 * (t137 * t138 * l + t174 * t177) * pi - t13 * (t165 * t166 * l + vXy * y * t124) * pi) * viscosity;
  const su2double t430 = t203 + t205;
  const su2double t442 = aPy * aPy;
  const su2double t446 = pXy * t150 * t248;
  const su2double t452 = pY * t201;
  const su2double t454 = aPxy * x;
  const su2double t457 = (t452 * l * aPy + t261 * t454) * rhoXy;
  const su2double t460 = t19 * x * t251;
  const su2double t474 = aRhoy * aRhoy;
  const su2double t475 = t474 * rhoY;
  const su2double t480 = pXy * t59;
  const su2double t486 = t235 * t2;
  const su2double t564 = t36 * (t221 * t219 + t223 * t22 / 0.2e1 + (t171 * t77 + t56 * t36) * t46 - t101 + t108) +
                         t56 * t243 +
                         conductivity * t341 * t338 *
                             (t44 * (t234 * t246 + t252 * t250) * rhoXy - t267 * aRhoxy * t264 - t19 * t219 * y * t10 -
                              t277 * t112 * t273 - t106 * t7 * t2 * t4 * pXy * rhoX * t260 + t288 * t250 +
                              (t42 * pX * t233 * t2 * pi * rhoY * t245 - t238 * t38 * t2 * pi * t291 +
                               t107 * t104 * t296 * t1 + t311 * t234 * t2 * t246 - t308 * t306 * t291) *
                                  l) *
                             pi;
  const su2double t565 =
      -0.2e1 *
          (t44 * t7 * t3 * rhoXy * rhoX * aRhox + t42 * t7 * t3 * rhoY * rhoX * aRhox + rhoX * rho0 * t7 * t2 * t4 +
           t308 * aRhox * t331 * t7 - t267 * t369 - t267 * t376) *
          conductivity * t341 * t366 *
          (t44 * t264 - t19 * t239 * y * t10 - t349 * t260 +
           (t311 * pX * t99 * aPx + t42 * t258 * aPx * rhoY + t237 * t296 * t1 + t7 * t306 * t1) * l) *
          pi -
      fourThird * t36 * t132 * t131 - fourThird * t56 * t132 * (-t398 + t399 / 0.2e1 + (t402 - t404 / 0.2e1) * l) * pi;
  const su2double t566 =
      -t77 * t192 - t171 * t428 +
      t77 * (t221 * t430 + t223 * t64 / 0.2e1 + (t143 * t36 + t88 * t77) * t46 + t203 + t205) + t88 * t243 -
      conductivity * t340 * t338 * t13 *
          (t44 * (-t236 * pi * t442 - t252 * t446) * rhoXy - t460 * aRhoxy * t457 + t19 * t430 * x * t10 +
           t277 * t150 * t273 - t106 * t59 * t2 * t40 * pXy * rhoY * t454 - t288 * t446 +
           (-pY * t38 * t486 * pi * rhoX * t442 - t42 * pY * t486 * pi * rhoY * t442 - pY * t486 * pi * rho0 * t442 +
            t238 * t42 * t2 * pi * t475 + t204 * t104 * t480 * t58 + t42 * t3 * t306 * t475) *
               l) *
          pi;
  const su2double t567 = 0.2e1 *
                             (-t44 * t59 * t3 * rhoXy * rhoY * aRhoy - t60 * aRhoy * t325 * t42 - t60 * aRhoy * t327 -
                              t460 * t369 - t460 * t376) *
                             conductivity * t340 * t366 * t13 *
                             (t44 * t457 + t19 * t239 * x * t10 + t349 * t454 +
                              (pY * t38 * t201 * aPy * rhoX + t42 * t452 * aPy * rhoY + t452 * aPy * rho0 +
                               t237 * t480 * t58 + t59 * t306 * t58) *
                                  l) *
                             pi -
                         t36 * t161 - t143 * t428 + 0.2e1 / 0.3e1 * t77 * t132 * t215 +
                         0.2e1 / 0.3e1 * t88 * t132 * (-t398 + 0.2e1 * t399 + (t402 - 0.2e1 * t404) * l) * pi;

  source[0] = t88 * t46 + t77 * t64 + t37 + t57;
  source[1] = t91 * t22 + 0.2e1 * t56 * t93 - t101 + t108 - fourThird * t132 * t131 + t77 * t36 * t64 +
              t77 * t143 * t46 + t88 * t93 - t161;
  source[2] = t77 * t37 + t77 * t57 + t171 * t93 - t192 + t193 * t64 + 0.2e1 * t88 * t77 * t46 + t203 + t205 +
              0.2e1 / 0.3e1 * t132 * t215;
  source[3] = 0.0;
  source[nDim + 1] = t564 + t565 + t566 + t567;
}

bool CMMSNSUnitQuadSolution::IsManufacturedSolution() const { return true; }
