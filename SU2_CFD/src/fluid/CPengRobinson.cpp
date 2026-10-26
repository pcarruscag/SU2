/*!
 * \file CPengRobinson.cpp
 * \brief Source of the Peng-Robinson model.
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

#include "../../include/fluid/CPengRobinson.hpp"

CPengRobinson::CPengRobinson(su2double valGamma, su2double r, su2double pstar, su2double tstar, su2double w)
    : CIdealGas(valGamma, r) {
  a = 0.45724 * gasConstant * gasConstant * tstar * tstar / pstar;
  b = 0.0778 * gasConstant * tstar / pstar;
  tstarCrit = tstar;
  zed = 1.0;

  if (w <= 0.49)
    k = 0.37464 + 1.54226 * w - 0.26992 * w * w;
  else
    k = 0.379642 + 1.48503 * w - 0.164423 * w * w + 0.016666 * w * w * w;
}

su2double CPengRobinson::Alpha2(su2double t) const {
  return (1 + k * (1 - sqrt(t / tstarCrit))) * (1 + k * (1 - sqrt(t / tstarCrit)));
}

su2double CPengRobinson::T_V_H(su2double v, su2double h) {
  su2double fv, valA, valB, c, t, d, atanh;
  su2double sqrt2 = sqrt(2.0);

  d = (v * v + 2 * b * v - b * b);

  atanh = (log(1.0 + (b * sqrt2 / (v + b))) - log(1.0 - (b * sqrt2 / (v + b)))) / 2.0;

  fv = atanh;

  valA = gasConstant * (1 / gammaMinusOne + v / (v - b)) - a * v * k * k / (tstarCrit * d);
  valB = a * k * (k + 1) / sqrt(tstarCrit) * (fv / (b * sqrt2) + 2 * v / d);
  c = h + a * (1 + k) * (1 + k) * (fv / (b * sqrt2) + v / d);

  t = (-valB + sqrt(valB * valB + 4 * valA * c)) / (2 * valA);  /// Only positive root considered

  return t * t;
}

su2double CPengRobinson::TPRho(su2double p, su2double rho) {
  su2double valA, valB, c, t, vb1, vb2;
  vb1 = (1 / rho - b);
  vb2 = (1 / rho / rho + 2 * b / rho - b * b);

  valA = gasConstant / vb1 - a * k * k / tstarCrit / vb2;

  valB = 2 * a * k * (k + 1) / sqrt(tstarCrit) / vb2;

  c = -p - a * (1 + k) * (1 + k) / vb2;

  t = (-valB + sqrt(valB * valB - 4 * valA * c)) / (2 * valA);
  t *= t;
  return t;
}

void CPengRobinson::SetTDStateRhoe(su2double rho, su2double e) {
  su2double dpDdT, dpDTD, deDdT, valCv;
  su2double valA, valB, c, sqrt2, fv, a2T, rho2, atanh;

  density = rho;
  staticEnergy = e;

  AD::StartPreacc();
  AD::SetPreaccIn(rho);
  AD::SetPreaccIn(e);

  rho2 = rho * rho;
  sqrt2 = sqrt(2.0);

  atanh = (log(1.0 + (rho * b * sqrt2 / (1 + rho * b))) - log(1.0 - (rho * b * sqrt2 / (1 + rho * b)))) / 2.0;

  fv = atanh;

  valA = gasConstant / gammaMinusOne;
  valB = a * k * (k + 1) * fv / (b * sqrt2 * sqrt(tstarCrit));
  c = a * (k + 1) * (k + 1) * fv / (b * sqrt2) + e;

  temperature = (-valB + sqrt(valB * valB + 4 * valA * c)) / (2 * valA);  /// Only positive root considered
  temperature *= temperature;

  a2T = Alpha2(temperature);

  valA = (1 / rho2 + 2 * b / rho - b * b);
  valB = 1 / rho - b;

  pressure = temperature * gasConstant / valB - a * a2T / valA;

  entropy = gasConstant / gammaMinusOne * log(temperature) + gasConstant * log(valB) -
            a * sqrt(a2T) * k * fv / (b * sqrt2 * sqrt(temperature * tstarCrit));

  dpDdT = (temperature * gasConstant / (valB * valB) - 2 * a * a2T * (1 / rho + b) / (valA * valA)) / (rho2);

  dpDTD = gasConstant / valB + a * k / valA * sqrt(a2T / (temperature * tstarCrit));

  valCv = gasConstant / gammaMinusOne + (a * k * (k + 1) * fv) / (2 * b * sqrt(2 * temperature * tstarCrit));

  dPdeRho = dpDTD / valCv;

  deDdT = -a * (1 + k) * sqrt(a2T) / valA / (rho2);

  dPdrhoE = dpDdT - dPdeRho * deDdT;

  soundSpeed2 = dPdrhoE + pressure / (rho2)*dPdeRho;

  dTdeRho = 1 / valCv;

  zed = pressure / (gasConstant * temperature * rho);

  AD::SetPreaccOut(temperature);
  AD::SetPreaccOut(soundSpeed2);
  AD::SetPreaccOut(dPdeRho);
  AD::SetPreaccOut(dPdrhoE);
  AD::SetPreaccOut(zed);
  AD::SetPreaccOut(dTdeRho);
  AD::SetPreaccOut(pressure);
  AD::SetPreaccOut(entropy);
  AD::EndPreacc();
}

void CPengRobinson::SetTDStatePT(su2double p, su2double t) {
  su2double toll = 1e-6;
  su2double valA, valB, z, dz = 1.0, f, f1, atanh;
  su2double rho, fv, e;
  su2double sqrt2 = sqrt(2.0);
  unsigned short nmax = 20, count = 0;

  AD::StartPreacc();
  AD::SetPreaccIn(p);
  AD::SetPreaccIn(t);

  valA = a * Alpha2(t) * p / (t * gasConstant) / (t * gasConstant);
  valB = b * p / (t * gasConstant);

  if (zed > 0.1)
    z = min(zed, 0.99);
  else
    z = 0.99;

  do {
    f = z * z * z + z * z * (valB - 1.0) + z * (valA - 2 * valB - 3 * valB * valB) +
        (valB * valB * valB + valB * valB - valA * valB);
    f1 = 3 * z * z + 2 * z * (valB - 1.0) + (valA - 2 * valB - 3 * valB * valB);
    dz = f / f1;
    z -= dz;
  } while (abs(dz) > toll && count < nmax);

  if (count == nmax) {
    cout << "Warning Newton-Raphson exceed number of max iteration in PT" << endl;
    cout << "Compressibility factor  " << z << " would be substituted with " << zed << endl;
  }
  // check if the solution is physical otherwise uses previous point  solution
  if (z <= 1.0001 && z >= 0.05 && count < nmax) zed = z;

  rho = p / (zed * gasConstant * t);

  atanh = (log(1.0 + (rho * b * sqrt2 / (1 + rho * b))) - log(1.0 - (rho * b * sqrt2 / (1 + rho * b)))) / 2.0;

  fv = atanh;

  e = t * gasConstant / gammaMinusOne - a * (k + 1) * sqrt(Alpha2(t)) * fv / (b * sqrt2);

  AD::SetPreaccOut(rho);
  AD::SetPreaccOut(e);
  AD::EndPreacc();

  SetTDStateRhoe(rho, e);
}

void CPengRobinson::SetTDStatePrho(su2double p, su2double rho) {
  SetEnergyPrho(p, rho);

  SetTDStateRhoe(rho, staticEnergy);
}

void CPengRobinson::SetTDStateHs(su2double h, su2double s) {
  su2double t, fv, sqrt2 = sqrt(2.0), valA;
  su2double f, v, atanh;
  su2double x1, x2, xmid, dx, fx1, fx2, fmid, rtb;
  su2double toll = 1e-9, factor = 0.2;
  su2double consS, consH;
  unsigned short countrtb = 0, ntry = 100, itmax = 100;

  valA = gasConstant / gammaMinusOne;
  t = h * gammaMinusOne / gasConstant / gamma;
  v = exp(-1 / gammaMinusOne * log(t) + s / gasConstant);

  x1 = 0.2 * v;
  x2 = 0.35 * v;

  t = T_V_H(x1, h);

  atanh = (log(1.0 + (b * sqrt2 / (x1 + b))) - log(1.0 - (b * sqrt2 / (x1 + b)))) / 2.0;
  fv = atanh;

  fx1 =
      valA * log(t) + gasConstant * log(x1 - b) - a * sqrt(Alpha2(t)) * k * fv / (b * sqrt2 * sqrt(t * tstarCrit)) - s;
  t = T_V_H(x2, h);

  atanh = (log(1.0 + (b * sqrt2 / (x2 + b))) - log(1.0 - (b * sqrt2 / (x2 + b)))) / 2.0;
  fv = atanh;

  fx2 =
      valA * log(t) + gasConstant * log(x2 - b) - a * sqrt(Alpha2(t)) * k * fv / (b * sqrt2 * sqrt(t * tstarCrit)) - s;

  // zbrac algorithm NR

  for (int j = 1; j <= ntry; j++) {
    if (fx1 * fx2 > 0.0) {
      if (fabs(fx1) < fabs(fx2)) {
        x1 += factor * (x1 - x2);
        t = T_V_H(x1, h);
        atanh = (log(1.0 + (b * sqrt2 / (x1 + b))) - log(1.0 - (b * sqrt2 / (x1 + b)))) / 2.0;
        fv = atanh;
        fx1 = valA * log(t) + gasConstant * log(x1 - b) -
              a * sqrt(Alpha2(t)) * k * fv / (b * sqrt2 * sqrt(t * tstarCrit)) - s;
      } else {
        x2 += factor * (x2 - x1);
        t = T_V_H(x2, h);
        atanh = (log(1.0 + (b * sqrt2 / (x2 + b))) - log(1.0 - (b * sqrt2 / (x2 + b)))) / 2.0;
        fv = atanh;
        fx2 = valA * log(t) + gasConstant * log(x2 - b) -
              a * sqrt(Alpha2(t)) * k * fv / (b * sqrt2 * sqrt(t * tstarCrit)) - s;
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
    t = T_V_H(xmid, h);
    atanh = (log(1.0 + (b * sqrt2 / (xmid + b))) - log(1.0 - (b * sqrt2 / (xmid + b)))) / 2.0;
    fv = atanh;
    fmid = valA * log(t) + gasConstant * log(xmid - b) -
           a * sqrt(Alpha2(t)) * k * fv / (b * sqrt2 * sqrt(t * tstarCrit)) - s;

    if (fmid <= 0.0) rtb = xmid;
    countrtb++;
  } while (abs(fmid) > toll && countrtb < itmax);

  v = xmid;
  if (countrtb == itmax) {
    cout << "Too many bisections in rtbis" << endl;
    cout << countrtb << endl;
  }
  if (v != v) {
    cout << "not physical solution found, h and s input " << h << " " << s << endl;
    SetTDStateRhoT(density, temperature);
  }

  t = T_V_H(v, h);
  SetTDStateRhoT(1 / v, t);

  // consistency check
  consH = abs(((staticEnergy + pressure / density) - h) / h);
  consS = abs((entropy - s) / s);

  if (consH > 1e-4 || consS > 1e-4) {
    cout << "TD consistency not verified in hs call" << endl;
  }
}

void CPengRobinson::SetEnergyPrho(su2double p, su2double rho) {
  su2double ad;
  su2double valA, valB, c, t, vb1, vb2, atanh;

  AD::StartPreacc();
  AD::SetPreaccIn(p);
  AD::SetPreaccIn(rho);

  vb1 = (1 / rho - b);
  vb2 = (1 / rho / rho + 2 * b / rho - b * b);

  valA = gasConstant / vb1 - a * k * k / tstarCrit / vb2;

  valB = 2 * a * k * (k + 1) / sqrt(tstarCrit) / vb2;

  c = -p - a * (1 + k) * (1 + k) / vb2;

  t = (-valB + sqrt(valB * valB - 4 * valA * c)) / (2 * valA);
  t *= t;

  atanh = (log(1.0 + (rho * b * sqrt(2.0) / (1 + rho * b))) - log(1.0 - (rho * b * sqrt(2.0) / (1 + rho * b)))) / 2.0;
  ad = a * (k + 1) * sqrt(Alpha2(t)) / (b * sqrt(2.0)) * atanh;

  staticEnergy = t * gasConstant / gammaMinusOne - ad;

  AD::SetPreaccOut(staticEnergy);
  AD::EndPreacc();
}

void CPengRobinson::SetTDStateRhoT(su2double rho, su2double t) {
  su2double fv, e, atanh;

  atanh = (log(1.0 + (rho * b * sqrt(2.0) / (1 + rho * b))) - log(1.0 - (rho * b * sqrt(2.0) / (1 + rho * b)))) / 2.0;
  fv = atanh;
  e = t * gasConstant / gammaMinusOne - a * (k + 1) * sqrt(Alpha2(t)) / (b * sqrt(2.0)) * fv;
  SetTDStateRhoe(rho, e);
}

void CPengRobinson::SetTDStatePs(su2double p, su2double s) {
  su2double t, rho, v, consP, consS, fv, valA, atanh;
  su2double x1, x2, fx1, fx2, f, fmid, rtb, dx, xmid, sqrt2 = sqrt(2.0);
  su2double toll = 1e-5, factor = 0.2;
  unsigned short count = 0, ntry = 100, itmax = 100;

  valA = gasConstant / gammaMinusOne;
  t = exp(gammaMinusOne / gamma * (s / gasConstant + log(p) - log(gasConstant)));
  v = (t * gasConstant) / p;

  if (zed < 0.9999) {
    x1 = zed * v;
    x2 = v;

  } else {
    x1 = 0.2 * v;
    x2 = v;
  }
  t = TPRho(p, 1.0 / x1);

  atanh = (log(1.0 + (b * sqrt2 / (x1 + b))) - log(1.0 - (b * sqrt2 / (x1 + b)))) / 2.0;
  fv = atanh;

  fx1 =
      valA * log(t) + gasConstant * log(x1 - b) - a * sqrt(Alpha2(t)) * k * fv / (b * sqrt2 * sqrt(t * tstarCrit)) - s;
  t = TPRho(p, 1.0 / x2);

  atanh = (log(1.0 + (b * sqrt2 / (x2 + b))) - log(1.0 - (b * sqrt2 / (x2 + b)))) / 2.0;
  fv = atanh;

  fx2 =
      valA * log(t) + gasConstant * log(x2 - b) - a * sqrt(Alpha2(t)) * k * fv / (b * sqrt2 * sqrt(t * tstarCrit)) - s;

  // zbrac algorithm NR

  for (int j = 1; j <= ntry; j++) {
    if (fx1 * fx2 > 0.0) {
      if (fabs(fx1) < fabs(fx2)) {
        x1 += factor * (x1 - x2);
        t = TPRho(p, 1.0 / x1);

        atanh = (log(1.0 + (b * sqrt2 / (x1 + b))) - log(1.0 - (b * sqrt2 / (x1 + b)))) / 2.0;
        fv = atanh;

        fx1 = valA * log(t) + gasConstant * log(x1 - b) -
              a * sqrt(Alpha2(t)) * k * fv / (b * sqrt2 * sqrt(t * tstarCrit)) - s;
      } else {
        t = TPRho(p, 1.0 / x2);

        atanh = (log(1.0 + (b * sqrt2 / (x2 + b))) - log(1.0 - (b * sqrt2 / (x2 + b)))) / 2.0;
        fv = atanh;

        fx2 = valA * log(t) + gasConstant * log(x2 - b) -
              a * sqrt(Alpha2(t)) * k * fv / (b * sqrt2 * sqrt(t * tstarCrit)) - s;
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
    t = TPRho(p, 1.0 / xmid);

    atanh = (log(1.0 + (b * sqrt2 / (xmid + b))) - log(1.0 - (b * sqrt2 / (xmid + b)))) / 2.0;
    fv = atanh;

    fmid = valA * log(t) + gasConstant * log(xmid - b) -
           a * sqrt(Alpha2(t)) * k * fv / (b * sqrt2 * sqrt(t * tstarCrit)) - s;
    if (fmid <= 0.0) rtb = xmid;
    count++;
  } while (abs(fmid) > toll && count < itmax);

  if (count == itmax) {
    cout << "Too many bisections in rtbis" << endl;
  }

  rho = 1.0 / xmid;
  t = TPRho(p, rho);
  SetTDStateRhoT(rho, t);

  consP = abs((pressure - p) / p);
  consS = abs((entropy - s) / s);

  if (consP > 1e-3 || consS > 1e-3) {
    cout << "TD consistency not verified in hs call" << endl;
  }
}

void CPengRobinson::ComputeDerivativeNRBCPrho(su2double p, su2double rho) {
  su2double dPdTRho, dPdrhoT, dPdsRho, der1Alpha;

  SetTDStatePrho(p, rho);

  der1Alpha = -k / (2 * sqrt(tstarCrit * temperature));
  dPdTRho = gasConstant * rho / (1.0 - rho * b) -
            2 * a * rho * rho * sqrt(Alpha2(temperature)) * der1Alpha / (1 + 2 * b * rho - b * b * rho * rho);
  dPdrhoT = gasConstant * temperature / (1.0 - rho * b) / (1.0 - rho * b) -
            2.0 * rho * a * Alpha2(temperature) * (1.0 + b * rho) / (1 + 2 * b * rho - b * b * rho * rho) /
                (1 + 2 * b * rho - b * b * rho * rho);

  dhdrhoP = -dPdrhoE / dPdeRho - p / rho / rho;
  dhdPRho = 1.0 / dPdeRho + 1.0 / rho;
  dPdsRho = rho * rho * (soundSpeed2 - dPdrhoT) / dPdTRho;
  dsdPRho = 1.0 / dPdsRho;
  dsdrhoP = -soundSpeed2 / dPdsRho;
}
