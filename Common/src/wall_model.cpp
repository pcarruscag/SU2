/*!
 * \file wall_model.cpp
 * \brief File, which contains the implementation for the wall model functions
 *        for large eddy simulations.
 * \author E. van der Weide, T. Economon, P. Urbanczyk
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

#include "../include/wall_model.hpp"
#include "../../SU2_CFD/include/fluid/CFluidModel.hpp"

/* Prototypes for Lapack functions, if MKL or LAPACK is used. */
#if defined(HAVE_MKL) || defined(HAVE_LAPACK)
#ifdef USE_SINGLE_PRECISION
#define GTSV_IMPL sgtsv_
#else
#define GTSV_IMPL dgtsv_
#endif
extern "C" void GTSV_IMPL(int*, int*, passivedouble*, passivedouble*, passivedouble*, passivedouble*, int*, int*);
#endif

CWallModel::CWallModel(CConfig* config) {
  /* Get the laminar and turbulent Prandtl number from config. */
  prLam = config->GetPrandtlLam();
  prTurb = config->GetPrandtlTurb();

  karman = config->GetwallModelKappa();  // von Karman constant -> k = 0.41; or 0.38;
}

void CWallModel::WallShearStressAndHeatFlux(const su2double rhoExchange, const su2double velExchange,
                                            const su2double muExchange, const su2double pExchange,
                                            const su2double wallHeatFlux, const bool heatFluxPrescribed,
                                            const su2double wallTemperature, const bool temperaturePrescribed,
                                            CFluidModel* fluidModel, su2double& tauWall, su2double& qWall,
                                            su2double& viscosityWall, su2double& kOverCvWall) {}

CWallModel1DEQ::CWallModel1DEQ(CConfig* config, const string& markerTag) : CWallModel(config) {
  /* Retrieve the integer and floating point information for this
     boundary marker. */
  const unsigned short* intInfo = config->GetWallFunctionIntInfo(markerTag);
  const su2double* doubleInfo = config->GetWallFunctionDoubleInfo(markerTag);

  /* Copy the data into the member variables. */
  numPoints = intInfo[0];
  hWm = doubleInfo[0];
  expansionRatio = doubleInfo[1];

  unsigned short nfa = numPoints + 1;
  su2double currentHeight = 1.0;

  /* Allocate the memory for the coordinates of the grid points used
     in the 1D equilibrium wall model. */
  yCv.resize(numPoints);
  yFa.resize(numPoints + 1);

  /* Determine the scaled version of the normal coordinates, where the
   first normal coordinate is simply 1.0. */

  yFa[0] = 0.0;
  for (unsigned short i = 1; i < nfa; ++i) {
    yFa[i] = yFa[i - 1] + currentHeight;
    yCv[i - 1] = 0.5 * (yFa[i] + yFa[i - 1]);
    currentHeight = currentHeight * expansionRatio;
  }

  su2double yMax = yCv[numPoints - 1];
  for (unsigned short i = 0; i < nfa; ++i) {
    yFa[i] = yFa[i] / yMax * hWm;
  }
  for (unsigned short i = 0; i < numPoints; ++i) {
    yCv[i] = yCv[i] / yMax * hWm;
  }
}

void CWallModel1DEQ::WallShearStressAndHeatFlux(const su2double tExchange, const su2double velExchange,
                                                const su2double muExchange, const su2double pExchange,
                                                const su2double wallHeatFlux, const bool heatFluxPrescribed,
                                                const su2double tWall, const bool temperaturePrescribed,
                                                CFluidModel* fluidModel, su2double& tauWall, su2double& qWall,
                                                su2double& viscosityWall, su2double& kOverCvWall) {
  /* Set tau wall to initial guess
   */
  tauWall = 0.5;
  qWall = 0.0;
  viscosityWall = 0.0;
  kOverCvWall = 0.0;

  /* Set some constants, assuming air at standard conditions
  Todo: Read values below from the config file or from solver.
   */
  // su2double c1 = 2.03929e-04;
  su2double c1 = 1.716e-5;
  su2double s = 110.4;
  su2double tRef = 273.15;
  su2double r = 287.058;
  su2double a = 17;
  su2double gamma = 1.4;
  su2double cP = (gamma * r) / (gamma - 1);
  su2double cV = r / (gamma - 1);
  su2double hWall = cP * tWall;
  su2double hBc = cP * tExchange;
  unsigned short nfa = numPoints + 1;

  /* Set up vectors
   */
  vector<su2double> t(nfa, tExchange);
  vector<su2double> muFa(nfa, muExchange);
  vector<su2double> tmp(nfa, 0.0);
  vector<su2double> u(numPoints, 0.0);
  vector<su2double> lower(numPoints - 1, 0.0);
  vector<su2double> upper(numPoints - 1, 0.0);
  vector<su2double> diagonal(numPoints, 0.0);
  vector<su2double> rhs(numPoints, 0.0);

  /* Set parameters for control
   */
  bool converged = false;
  unsigned short iter = 0, maxIter = 25;
  su2double tauWallPrev = 0.0, tol = 1e-3, auxRhs = 0.0;
  su2double qWallPrev = 0.0;
  su2double mut, nu, muLam, rho, utau, yPlus, d;

  while (!converged) {
    iter += 1;
    if (iter == maxIter) converged = true;

    tauWallPrev = tauWall;
    qWallPrev = qWall;

    /* Calculate total viscosity
    note: rho and muLam will be a function of temperature when solving an energy equation
     */
    for (unsigned short i = 0; i < nfa; ++i) {
      muLam = c1 * pow(t[i] / tRef, 1.5) * ((tRef + s) / (t[i] + s));
      muFa[i] = muLam;
    }

    for (unsigned short i = 1; i < nfa; ++i) {
      rho = pExchange / (r * t[i]);
      nu = muFa[i] / rho;
      utau = sqrt(tauWall / rho);
      yPlus = yFa[i] * utau / nu;
      d = pow(1.0 - exp((-yPlus) / a), 2.0);
      mut = rho * karman * yFa[i] * utau * d;
      muFa[i] += mut;
    }

    /* Momentum matrix
     The solution vector is u at y_cv
     */
    lower.assign(numPoints - 1, 0.0);
    upper.assign(numPoints - 1, 0.0);
    diagonal.assign(numPoints, 0.0);
    rhs.assign(numPoints, 0.0);

    /* Top bc
     */
    diagonal[numPoints - 1] = 1.0;
    rhs[numPoints - 1] = velExchange;

    /* Internal cvs
     */
    for (unsigned short i = 1; i < (numPoints - 1); ++i) {
      upper[i] = muFa[i + 1] / (yCv[i + 1] - yCv[i]);
      lower[i - 1] = muFa[i] / (yCv[i] - yCv[i - 1]);
      diagonal[i] = -1.0 * (upper[i] + lower[i - 1]);
    }

    /* Wall BC
     */
    upper[0] = muFa[1] / (yCv[1] - yCv[0]);
    diagonal[0] = -1.0 * (upper[0] + muFa[0] / (yCv[0] - yFa[0]));
    rhs[0] = 0.0;

    /* Solve the matrix problem to get the velocity field
       - rhs returns the solution
    */
#if (defined(HAVE_MKL) || defined(HAVE_LAPACK)) && !(defined(CODI_REVERSE_TYPE) || defined(CODI_FORWARD_TYPE))
    int info, nrhs = 1;

    GTSV_IMPL(&numPoints, &nrhs, lower.data(), diagonal.data(), upper.data(), rhs.data(), &numPoints, &info);
    if (info != 0) SU2_MPI::Error("Unsuccessful call to dgtsv_", CURRENT_FUNCTION);
#else
    SU2_MPI::Error("Not compiled with MKL or LAPACK support", CURRENT_FUNCTION);
#endif

    u = rhs;

    /* Update total viscosity
     */
    for (unsigned short i = 0; i < nfa; ++i) {
      muLam = c1 * pow(t[i] / tRef, 1.5) * ((tRef + s) / (t[i] + s));
      muFa[i] = muLam;
      tmp[i] = muLam / prLam;
    }
    /* Update tauWall
     */
    tauWall = muFa[0] * (u[0] - 0.0) / (yCv[0] - yFa[0]);
    for (unsigned short i = 1; i < nfa; ++i) {
      rho = pExchange / (r * t[i]);
      nu = muFa[i] / rho;
      utau = sqrt(tauWall / rho);
      yPlus = yFa[i] * utau / nu;
      d = pow(1.0 - exp((-yPlus) / a), 2.0);
      mut = rho * karman * yFa[i] * utau * d;
      muFa[i] += mut;
      tmp[i] += mut / prTurb;
    }

    /* Energy matrix
     The Solution vector is Enthalpy at y_cv
     */
    lower.assign(numPoints - 1, 0.0);
    upper.assign(numPoints - 1, 0.0);
    diagonal.assign(numPoints, 0.0);
    rhs.assign(numPoints, 0.0);

    /* Internal cvs
     */
    for (unsigned short i = 1; i < (numPoints - 1); ++i) {
      upper[i] = tmp[i + 1] / (yCv[i + 1] - yCv[i]);
      lower[i - 1] = tmp[i] / (yCv[i] - yCv[i - 1]);
      diagonal[i] = -1.0 * (upper[i] + lower[i - 1]);
    }

    /* Top BC
     */
    diagonal[numPoints - 1] = 1.0;

    /* Wall BC
     */
    upper[0] = tmp[1] / (yCv[1] - yCv[0]);
    diagonal[0] = -1.0 * (upper[0] + tmp[0] / (yCv[0] - yFa[0]));
    auxRhs = tmp[0] / (yCv[0] - yFa[0]);

    /* RHS of the Energy equation
       - Compute flux -- (mu + mu_t) * u * du/dy --
     */

    /* Zero flux at the wall
     */
    tmp[0] = 0.;
    for (unsigned short i = 1; i < numPoints; ++i) {
      tmp[i] = 0.5 * (muFa[i]) * (u[i] + u[i - 1]) * (u[i] - u[i - 1]) / (yCv[i] - yCv[i - 1]);
    }
    for (unsigned short i = 0; i < (numPoints - 1); ++i) {
      rhs[i] = -tmp[i + 1] + tmp[i];
    }

    if (heatFluxPrescribed) {
      /* dT/dy = 0 -> Twall = t[1] */
      hWall = cP * t[1];
    }

    rhs[0] -= auxRhs * hWall;
    rhs[numPoints - 1] = hBc;

    /* Solve the matrix problem to get the Enthalpy field
     */
#if (defined(HAVE_MKL) || defined(HAVE_LAPACK)) && !(defined(CODI_REVERSE_TYPE) || defined(CODI_FORWARD_TYPE))
    GTSV_IMPL(&numPoints, &nrhs, lower.data(), diagonal.data(), upper.data(), rhs.data(), &numPoints, &info);
    if (info != 0) SU2_MPI::Error("Unsuccessful call to dgtsv_", CURRENT_FUNCTION);
#else
    SU2_MPI::Error("Not compiled with MKL or LAPACK support", CURRENT_FUNCTION);
#endif

    /* Get Temperature from enthalpy
      - Temperature will be at face
     */
    t[0] = hWall / cP;
    t[numPoints] = hBc / cP;
    for (unsigned short i = 0; i < numPoints - 1; i++) {
      t[i + 1] = 0.5 * (rhs[i] + rhs[i + 1]) / cP;
    }

    /* Final update tauWall
     */
    muLam = c1 * pow(t[0] / tRef, 1.5) * ((tRef + s) / (t[0] + s));

    /* These quantities will be returned.
     */
    tauWall = muLam * (u[0] - 0.0) / (yCv[0] - yFa[0]);
    qWall = muLam * (cP / prLam) * -(t[1] - t[0]) / (yFa[1] - yFa[0]);
    viscosityWall = muLam;
    // kOverCvWall = cP / cV * (mu[0]/Pr_lam + muTurb[0]/Pr_turb);
    kOverCvWall = cP / cV * (muLam / prLam);

    /* Final check of the Y+
     */
    rho = pExchange / (r * t[0]);
    if (yCv[0] * sqrt(tauWall / rho) / (muLam / rho) > 1.0)
      SU2_MPI::Error("Y+ greater than one: Increase the number of points or growth ratio.", CURRENT_FUNCTION);

    /* Define a norm */
    bool tauConverged = abs(tauWall - tauWallPrev) < fmax(tol * abs(tauWall), EPS);
    bool qConverged = abs(qWall - qWallPrev) < fmax(tol * abs(qWall), EPS);

    if (tauConverged && qConverged) {
      converged = true;
    }
  }
}

CWallModelLogLaw::CWallModelLogLaw(CConfig* config, const string& markerTag) : CWallModel(config) {
  c = 5.25; /* Constant to match the Reichardt BL profile ->  C = 4.1;  or 5.25. */

  /* Retrieve the floating point information for this boundary marker
     and set the exchange height. */
  const su2double* doubleInfo = config->GetWallFunctionDoubleInfo(markerTag);
  hWm = doubleInfo[0];
}

void CWallModelLogLaw::WallShearStressAndHeatFlux(const su2double tExchange, const su2double velExchange,
                                                  const su2double muExchange, const su2double pExchange,
                                                  const su2double wallHeatFlux, const bool heatFluxPrescribed,
                                                  const su2double wallTemperature, const bool temperaturePrescribed,
                                                  CFluidModel* fluidModel, su2double& tauWall, su2double& qWall,
                                                  su2double& viscosityWall, su2double& kOverCvWall) {
  /* Set the wall temperature, depending whether or not the temperature
     was prescribed and initialize the fluid model. */
  const su2double tWall = temperaturePrescribed ? wallTemperature : tExchange;

  fluidModel->SetTDStatePT(pExchange, tWall);

  /* Get the required data from the fluid model. */
  const su2double rhoWall = fluidModel->GetDensity();
  const su2double muWall = fluidModel->GetLaminarViscosity();
  const su2double cP = fluidModel->GetCp();
  const su2double cV = fluidModel->GetCv();
  const su2double nuWall = muWall / rhoWall;

  /* Initial guess of the friction velocity. */
  su2double uTau = max(0.01 * velExchange, 1.e-5);

  /* Set parameters for control of the Newton iteration. */
  bool converged = false;
  unsigned short iter = 0, maxIter = 50;
  const su2double tol = 1e-3;

  while (!converged) {
    iter += 1;
    if (iter == maxIter) converged = true;

    const su2double uTau0 = uTau;
    const su2double yPlus = uTau0 * hWm / nuWall;

    /* Reichardt boundary layer analytical law
       fprime is the differentiation of the Reichardt law with repect to uTau.
     */
    const su2double fval =
        velExchange / uTau0 -
        ((c - log(karman) / karman) * (1.0 - exp(-yPlus / 11.0) - (yPlus / 11.0) * exp(-0.33 * yPlus))) -
        log(karman * yPlus + 1.0) / karman;
    const su2double fprime =
        -velExchange / pow(uTau0, 2.0) +
        (-c + log(karman) / karman) * (-(1.0 / 11.0) * hWm * exp(-0.33 * yPlus) / nuWall +
                                       (1.0 / 11.0) * hWm * exp(-(1.0 / 11.0) * yPlus) / nuWall +
                                       (1.0 / 33.0) * uTau0 * pow(hWm, 2.0) * exp(-0.33 * yPlus) / pow(nuWall, 2.0)) -
        hWm / (nuWall * (karman * yPlus + 1.0));

    /* Newton method
     */
    const su2double newtonStep = fval / fprime;
    uTau = uTau0 - newtonStep;

    /* Define a norm
     */
    if (abs(1.0 - uTau / uTau0) < tol) converged = true;
  }

  tauWall = rhoWall * pow(uTau, 2.0);

  if (temperaturePrescribed) {
    /* The Kader's law will be used to approximate the variations of the temperature inside the boundary layer.
     */
    const su2double yPlus = uTau * hWm / nuWall;
    const su2double lhs = -((tExchange - tWall) * rhoWall * cP * uTau);
    const su2double gamma = -(0.01 * (prLam * pow(yPlus, 4.0)) / (1.0 + 5.0 * yPlus * pow(prLam, 3.0)));
    const su2double rhs1 = prLam * yPlus * exp(gamma);
    const su2double rhs2 =
        (2.12 * log(1.0 + yPlus) + pow((3.85 * pow(prLam, (1.0 / 3.0)) - 1.3), 2.0) + 2.12 * log(prLam)) *
        exp(1.0 / fmin(gamma, -EPS));
    qWall = lhs / (rhs1 + rhs2);
  } else {
    qWall = wallHeatFlux;
  }

  viscosityWall = muWall;
  kOverCvWall = fluidModel->GetThermalConductivity() / cV;
}
