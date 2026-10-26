/*!
 * \file CVanDerWaalsGas.cpp
 * \brief Source of the Polytropic Van der Waals model.
 * \author S. Vitale, G. Gori, M. Pini, A. Guardone, P. Colonna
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

#include "../../include/fluid/CVanDerWaalsGas.hpp"

CVanDerWaalsGas::CVanDerWaalsGas(su2double valGamma, su2double r, su2double pstar, su2double tstar)
    : CIdealGas(valGamma, r) {
  a = 27.0 / 64.0 * gasConstant * gasConstant * tstar * tstar / pstar;
  b = 1.0 / 8.0 * gasConstant * tstar / pstar;
  zed = 1.0;
}

void CVanDerWaalsGas::SetTDStateRhoe(su2double rho, su2double e) {
  density = rho;
  staticEnergy = e;

  pressure = gammaMinusOne * density / (1.0 - density * b) * (staticEnergy + density * a) - a * density * density;
  temperature = (pressure + density * density * a) * ((1 - density * b) / (density * gasConstant));
  entropy = gasConstant * (log(temperature) / gammaMinusOne + log(1 / density - b));

  dPdeRho = density * gammaMinusOne / (1.0 - density * b);
  dPdrhoE = gammaMinusOne / (1.0 - density * b) *
                ((staticEnergy + 2 * density * a) + density * b * (staticEnergy + density * a) / (1.0 - density * b)) -
            2 * density * a;
  dTdrhoE = gammaMinusOne / gasConstant * a;
  dTdeRho = gammaMinusOne / gasConstant;

  soundSpeed2 = dPdrhoE + pressure / (density * density) * dPdeRho;

  zed = pressure / (gasConstant * temperature * density);
}

void CVanDerWaalsGas::SetTDStatePT(su2double p, su2double t) {
  su2double toll = 1e-5;
  unsigned short nmax = 20, count = 0;
  su2double valA, valB, z, dz = 1.0, f, f1;
  valA = a * p / (t * gasConstant) / (t * gasConstant);
  valB = b * p / (t * gasConstant);

  if (zed > 0.1)
    z = min(zed, 0.99);
  else
    z = 0.99;

  do {
    f = z * z * z - z * z * (valB + 1.0) + z * valA - valA * valB;
    f1 = 3 * z * z - 2 * z * (valB + 1.0) + valA;
    dz = f / f1;
    z -= 0.7 * dz;
    count++;
  } while (abs(dz) > toll && count < nmax);

  if (count == nmax) {
    cout << "Warning Newton-Raphson exceed number of max iteration in PT" << endl;
    cout << "Compressibility factor  " << z << " would be substituted with " << zed << endl;
  }

  // check if the solution is physical otherwise uses previous point solution
  if (z <= 1.01 && z >= 0.05 && count < nmax) zed = z;

  density = p / (zed * gasConstant * t);

  su2double e = t * gasConstant / gammaMinusOne - a * density;
  SetTDStateRhoe(density, e);
}

void CVanDerWaalsGas::SetTDStatePrho(su2double p, su2double rho) {
  SetEnergyPrho(p, rho);
  SetTDStateRhoe(rho, staticEnergy);
}

void CVanDerWaalsGas::SetTDStateHs(su2double h, su2double s) {
  su2double v, t, rho, f, fmid, rtb;
  su2double x1, x2, xmid, dx, fx1, fx2;
  su2double toll = 1e-5, factor = 0.2;
  unsigned short count = 0, ntry = 100, itmax = 100;
  su2double consS, consH;

  t = 1.0 * h * gammaMinusOne / gasConstant / gamma;
  v = exp(-1 / gammaMinusOne * log(t) + s / gasConstant);
  x1 = 0.2 * v;
  x2 = 0.35 * v;
  fx1 = log(x1 - b) - s / gasConstant +
        log((h + 2 * a / x1) / gasConstant / (1 / gammaMinusOne + x1 / (x1 - b))) / gammaMinusOne;
  fx2 = log(x2 - b) - s / gasConstant +
        log((h + 2 * a / x2) / gasConstant / (1 / gammaMinusOne + x2 / (x2 - b))) / gammaMinusOne;

  // zbrac algorithm NR
  for (int j = 1; j <= ntry; j++) {
    if (fx1 * fx2 > 0.0) {
      if (fabs(fx1) < fabs(fx2)) {
        x1 += factor * (x1 - x2);
        fx1 = log(x1 - b) - s / gasConstant +
              log((h + 2 * a / x1) / gasConstant / (1 / gammaMinusOne + x1 / (x1 - b))) / gammaMinusOne;
      } else {
        x2 += factor * (x2 - x1);
        fx2 = log(x2 - b) - s / gasConstant +
              log((h + 2 * a / x2) / gasConstant / (1 / gammaMinusOne + x2 / (x2 - b))) / gammaMinusOne;
      }
    }
  }

  // rtbis algorithm NR
  f = fx1;
  fmid = fx2;
  if (f * fmid >= 0.0) {
    cout << "Root must be bracketed for bisection in rtbis" << endl;
    SetTDStateRhoT(density, temperature);
  }
  rtb = f < 0.0 ? (static_cast<void>(dx = x2 - x1), x1) : (static_cast<void>(dx = x1 - x2), x2);
  do {
    xmid = rtb + (dx *= 0.5);
    fmid = log(xmid - b) - s / gasConstant +
           log((h + 2 * a / xmid) / gasConstant / (1 / gammaMinusOne + xmid / (xmid - b))) / gammaMinusOne;
    if (fmid <= 0.0) rtb = xmid;
    count++;
  } while (abs(fmid) > toll && count < itmax);

  v = xmid;
  if (count == itmax) {
    cout << "Too many bisections in rtbis" << endl;
  }

  rho = 1 / v;
  t = (h + 2 * a / v) / gasConstant / (1 / gammaMinusOne + v / (v - b));
  SetTDStateRhoT(rho, t);

  consH = abs(((staticEnergy + pressure / density) - h) / h);
  consS = abs((entropy - s) / s);

  if (consH > 1e-3 || consS > 1e-3) {
    cout << "TD consistency not verified in hs call" << endl;
  }
}

void CVanDerWaalsGas::SetEnergyPrho(su2double p, su2double rho) {
  su2double t = (p + rho * rho * a) * (1 - rho * b) / (rho * gasConstant);
  staticEnergy = t * gasConstant / gammaMinusOne - rho * a;
}

void CVanDerWaalsGas::SetTDStateRhoT(su2double rho, su2double t) {
  su2double e = t * gasConstant / gammaMinusOne - a * rho;
  SetTDStateRhoe(rho, e);
}

void CVanDerWaalsGas::SetTDStatePs(su2double p, su2double s) {
  su2double t, rho, consP, consS;
  su2double x1, x2, fx1, fx2, f, fmid, t1, t2, rtb, dx, xmid;
  su2double toll = 1e-5, factor = 0.2;
  unsigned short count = 0, ntry = 100, itmax = 100;

  t = exp(gammaMinusOne / gamma * (s / gasConstant + log(p) - log(gasConstant)));
  rho = p / (t * gasConstant);

  if (zed < 0.9999) {
    x1 = rho;
    x2 = rho / zed;

  } else {
    x1 = rho;
    x2 = rho / 0.5;
  }
  t1 = (p + x1 * x1 * a) * ((1 - x1 * b) / (x1 * gasConstant));
  fx1 = gasConstant * (log(t1) / gammaMinusOne + log(1 / x1 - b)) - s;
  t2 = (p + x2 * x2 * a) * ((1 - x2 * b) / (x2 * gasConstant));
  fx2 = gasConstant * (log(t2) / gammaMinusOne + log(1 / x2 - b)) - s;

  // zbrac algorithm NR
  for (int j = 1; j <= ntry; j++) {
    if (fx1 * fx2 > 0.0) {
      if (fabs(fx1) < fabs(fx2)) {
        x1 += factor * (x1 - x2);
        t1 = (p + x1 * x1 * a) * ((1 - x1 * b) / (x1 * gasConstant));
        fx1 = gasConstant * (log(t1) / gammaMinusOne + log(1 / x1 - b)) - s;
      } else {
        x2 += factor * (x2 - x1);
        t2 = (p + x2 * x2 * a) * ((1 - x2 * b) / (x2 * gasConstant));
        fx2 = gasConstant * (log(t2) / gammaMinusOne + log(1 / x2 - b)) - s;
      }
    }
  }

  // rtbis algorithm NR
  f = fx1;
  fmid = fx2;
  if (f * fmid >= 0.0) {
    cout << "Root must be bracketed for bisection in rtbis" << endl;
    SetTDStateRhoT(density, temperature);
  }
  rtb = f < 0.0 ? (static_cast<void>(dx = x2 - x1), x1) : (static_cast<void>(dx = x1 - x2), x2);
  do {
    xmid = rtb + (dx *= 0.5);
    t = (p + xmid * xmid * a) * ((1 - xmid * b) / (xmid * gasConstant));
    fmid = gasConstant * (log(t) / gammaMinusOne + log(1 / xmid - b)) - s;
    if (fmid <= 0.0) rtb = xmid;
    count++;
  } while (abs(fmid) > toll && count < itmax);

  if (count == itmax) {
    cout << "Too many bisections in rtbis" << endl;
  }

  rho = xmid;
  t = (p + rho * rho * a) * ((1 - rho * b) / (rho * gasConstant));
  SetTDStateRhoT(rho, t);

  consP = abs((pressure - p) / p);
  consS = abs((entropy - s) / s);

  if (consP > 1e-3 || consS > 1e-3) {
    cout << "TD consistency not verified in hs call" << endl;
  }
}

void CVanDerWaalsGas::ComputeDerivativeNRBCPrho(su2double p, su2double rho) {
  su2double dPdTRho, dPdrhoT, dPdsRho;

  SetTDStatePrho(p, rho);

  dPdTRho = gasConstant * rho / (1.0 - rho * b);
  dPdrhoT = gasConstant * temperature / (1.0 - rho * b) / (1.0 - rho * b) - 2.0 * rho * a;

  dhdrhoP = -dPdrhoE / dPdeRho - p / rho / rho;
  dhdPRho = 1.0 / dPdeRho + 1.0 / rho;
  dPdsRho = rho * rho * (soundSpeed2 - dPdrhoT) / dPdTRho;
  dsdPRho = 1.0 / dPdsRho;
  dsdrhoP = -soundSpeed2 / dPdsRho;
}
