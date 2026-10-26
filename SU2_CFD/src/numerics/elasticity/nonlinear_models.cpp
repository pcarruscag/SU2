/*!
 * \file nonlinear_models.cpp
 * \brief Definition of nonlinear constitutive models.
 * \author R. Sanchez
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

#include "../../../include/numerics/elasticity/nonlinear_models.hpp"


CFEMNeoHookeanComp::CFEMNeoHookeanComp(unsigned short valNDim,
                                           unsigned short valNVar,
                                           const CConfig *config) :
                                           CFEANonlinearElasticity(valNDim, valNVar, config) {
}

void CFEMNeoHookeanComp::ComputePlaneStressTerm(CElement *element, const CConfig *config, unsigned short iGauss) {

  const su2double thermalStress = thermalStressTerm * (element->GetTemperature(iGauss) - referenceTemperature);

  // Tolerate for NR method.
  const su2double nrtol = 1E-14;

  // jRed: reduced jacobian, for the 2x2 submatrix of F.
  const su2double jRed = fMat[0][0] * fMat[1][1] - fMat[1][0] * fMat[0][1];
  // cte: constant term in the NR method
  const su2double cte = lambda*log(jRed) - mu + thermalStress;

  // f(f33) = mu*f33^2 + lambda*ln(f33) + (lambda*ln(jRed)-mu+thermalStress) = 0
  // f'(f33) = 2*mu*f33 + lambda/f33

  // Initialize as plane strain.
  su2double xk = 1.0;
  for (auto iNR = 0; iNR < 20; ++iNR) {
    const su2double fx = mu * pow(xk, 2) + lambda * log(xk) + cte;
    const su2double fpx = 2 * mu * xk + lambda / xk;
    f33 = xk - fx / fpx;
    if (fabs(f33 - xk) < nrtol) break;
    xk = f33;
  }
  if (fabs(f33 - xk) >= nrtol) {
    std::cout << "WARNING: Plane Stress term did not converge (residual = " << fabs(f33 - xk) << ")\n";
  }
}

void CFEMNeoHookeanComp::ComputeConstitutiveMatrix(CElement *element, const CConfig *config) {

  su2double muP = 0.0, lambdaP = 0.0;

  /*--- This can be done in a better way ---*/
  if (jF != 0.0) {
    muP = (mu - lambda*log(jF))/jF;
    lambdaP = lambda/jF;
  }

  /*--- Assuming plane strain ---*/

  su2double lbd2Mu = lambdaP + 2.0 * muP;

  if (nDim == 2) {
    dMat[0][0] = lbd2Mu;   dMat[0][1] = lambdaP;  dMat[0][2] = 0.0;
    dMat[1][0] = lambdaP;  dMat[1][1] = lbd2Mu;   dMat[1][2] = 0.0;
    dMat[2][0] = 0.0;       dMat[2][1] = 0.0;       dMat[2][2] = muP;
  }
  else {
    dMat[0][0] = lbd2Mu;    dMat[0][1] = lambdaP;   dMat[0][2] = lambdaP;   dMat[0][3] = 0.0;   dMat[0][4] = 0.0;   dMat[0][5] = 0.0;
    dMat[1][0] = lambdaP;   dMat[1][1] = lbd2Mu;    dMat[1][2] = lambdaP;   dMat[1][3] = 0.0;   dMat[1][4] = 0.0;   dMat[1][5] = 0.0;
    dMat[2][0] = lambdaP;   dMat[2][1] = lambdaP;   dMat[2][2] = lbd2Mu;    dMat[2][3] = 0.0;   dMat[2][4] = 0.0;   dMat[2][5] = 0.0;
    dMat[3][0] = 0.0;        dMat[3][1] = 0.0;        dMat[3][2] = 0.0;        dMat[3][3] = muP;  dMat[3][4] = 0.0;   dMat[3][5] = 0.0;
    dMat[4][0] = 0.0;        dMat[4][1] = 0.0;        dMat[4][2] = 0.0;        dMat[4][3] = 0.0;   dMat[4][4] = muP;  dMat[4][5] = 0.0;
    dMat[5][0] = 0.0;        dMat[5][1] = 0.0;        dMat[5][2] = 0.0;        dMat[5][3] = 0.0;   dMat[5][4] = 0.0;   dMat[5][5] = muP;
  }

}

void CFEMNeoHookeanComp::ComputeStressTensorFEA(CElement *element, const CConfig *config, unsigned short iGauss) {

  unsigned short iVar,jVar;
  su2double muJ = 0.0, valLambdaJ = 0.0;

  /*--- This can be done in a better way ---*/
  if (jF != 0.0) {
    muJ = mu/jF;
    valLambdaJ = lambda/jF;
  }

  const su2double thermalStress = thermalStressTerm * (element->GetTemperature(iGauss) - referenceTemperature);

  for (iVar = 0; iVar < 3; iVar++) {
    for (jVar = 0; jVar < 3; jVar++) {
      su2double dij = Deltaij(iVar,jVar);
      stressTensor[iVar][jVar] = muJ * (bMat[iVar][jVar] - dij) + (valLambdaJ * log(jF) + thermalStress) * dij;
    }
  }

}

CFEMKnowlesNearInc::CFEMKnowlesNearInc(unsigned short valNDim, unsigned short valNVar,
                        const CConfig *config) : CFEANonlinearElasticity(valNDim, valNVar, config) {

  /* -- The formulation adopted for this material model has been described by:
   * --
   * -- Suchocki, C., A Finite Element Implementation of Knowles stored-energy function:
   * -- theory, coding and applications, Archive of Mechanical Engineering, Vol. 58, pp. 319-346 (2011).
   * --
   * -- DOI: 10.2478/v10180-011-0021-7
   */

  bk = config->GetKnowlesB();
  nk = config->GetKnowlesN();

  trbbar = 0.0;
  ek     = 0.0;
  pr     = 0.0;

}

void CFEMKnowlesNearInc::ComputePlaneStressTerm(CElement *element, const CConfig *config, unsigned short iGauss) {

  SU2_MPI::Error("This material model cannot (yet) be used for plane stress.",CURRENT_FUNCTION);

}

void CFEMKnowlesNearInc::ComputeConstitutiveMatrix(CElement *element, const CConfig *config) {

  /* -- Suchocki (2011) (full reference in class constructor). ---*/

  /*--- Computation of the tensor cijkl ---*/

  unsigned short iVar, jVar, kVar, lVar;

  for (iVar = 0; iVar < 3; iVar++){
    for (jVar = 0; jVar < 3; jVar++){
      for (kVar = 0; kVar < 3; kVar++){
        for (lVar = 0; lVar < 3; lVar++){
          cijkl[iVar][jVar][kVar][lVar] =
            term1 * ((1.0/2.0)*( Deltaij(iVar,kVar)*bMatIso[jVar][lVar]
                      +Deltaij(jVar,lVar)*bMatIso[iVar][kVar]
                      +Deltaij(iVar,lVar)*bMatIso[jVar][kVar]
                      +Deltaij(jVar,kVar)*bMatIso[iVar][lVar])
                 +(2.0/3.0)*(trbbar*Deltaij(iVar,jVar)*Deltaij(kVar,lVar)
                      -bMatIso[iVar][jVar]*Deltaij(kVar,lVar)
                      -Deltaij(iVar,jVar)*bMatIso[kVar][lVar]))
             +term2 * ( bMatIso[iVar][jVar]*bMatIso[kVar][lVar]
                - trbbar*(bMatIso[iVar][jVar]*Deltaij(kVar,lVar)
                     +Deltaij(iVar,jVar)*bMatIso[kVar][lVar])
                + pow(trbbar,2.0) * Deltaij(iVar,jVar) * Deltaij(kVar,lVar))
             +kappa * (2.0 * jF - 1.0) * Deltaij(iVar,jVar) * Deltaij(kVar,lVar);

        }
      }
    }
  }

  /*--- Reorganizing the tensor into the matrix D ---*/

  AssignCijklDMat();


}

void CFEMKnowlesNearInc::ComputeStressTensorFEA(CElement *element, const CConfig *config, unsigned short iGauss) {

  /*--- Suchocki (2011) (full reference in class constructor). ---*/

  unsigned short iVar, jVar;

  /*--- Compute the isochoric deformation gradient Fbar and left Cauchy-Green tensor bbar ---*/
  ComputeIsochoricFB();

  trbbar = (bMatIso[0][0] + bMatIso[1][1] + bMatIso[2][2]) / 3.0;
  term1 = (mu / jF) * pow((1 + (bk / nk) * (3.0 * trbbar - 3.0)), (nk-1.0));
  term2 = 2.0 * (mu / jF) * (bk * (nk - 1.0) / nk) *
      pow((1.0 + (bk / nk) * (3.0 * trbbar - 3.0)), (nk-2.0));

  ek = kappa * (2.0 * jF - 1.0);
  pr = kappa * (jF - 1.0);

  const su2double thermalStress = thermalStressTerm * (element->GetTemperature(iGauss) - referenceTemperature);

  for (iVar = 0; iVar < 3; iVar++){
    for (jVar = 0; jVar < 3; jVar++){
      stressTensor[iVar][jVar] = term1 * (bMatIso[iVar][jVar] - Deltaij(iVar,jVar)*trbbar) +
                                  Deltaij(iVar,jVar) * (pr + thermalStress);
    }
  }

}

CFEMDielectricElastomer::CFEMDielectricElastomer(unsigned short valNDim, unsigned short valNVar, const CConfig *config) :
                          CFEANonlinearElasticity(valNDim, valNVar, config) {}

void CFEMDielectricElastomer::ComputeConstitutiveMatrix(CElement *element, const CConfig *config) {

  /*--- This reduces performance by now, but it is temporal ---*/

  if (nDim == 2){
    dMat[0][0] = 0.0;  dMat[0][1] = 0.0;  dMat[0][2] = 0.0;
    dMat[1][0] = 0.0;  dMat[1][1] = 0.0;  dMat[1][2] = 0.0;
    dMat[2][0] = 0.0;  dMat[2][1] = 0.0;  dMat[2][2] = 0.0;
  }
  else {
    dMat[0][0] = 0.0;  dMat[0][1] = 0.0;  dMat[0][2] = 0.0;  dMat[0][3] = 0.0;  dMat[0][4] = 0.0;  dMat[0][5] = 0.0;
    dMat[1][0] = 0.0;  dMat[1][1] = 0.0;  dMat[1][2] = 0.0;  dMat[1][3] = 0.0;  dMat[1][4] = 0.0;  dMat[1][5] = 0.0;
    dMat[2][0] = 0.0;  dMat[2][1] = 0.0;  dMat[2][2] = 0.0;  dMat[2][3] = 0.0;  dMat[2][4] = 0.0;  dMat[2][5] = 0.0;
    dMat[3][0] = 0.0;  dMat[3][1] = 0.0;  dMat[3][2] = 0.0;  dMat[3][3] = 0.0;  dMat[3][4] = 0.0;  dMat[3][5] = 0.0;
    dMat[4][0] = 0.0;  dMat[4][1] = 0.0;  dMat[4][2] = 0.0;  dMat[4][3] = 0.0;  dMat[4][4] = 0.0;  dMat[4][5] = 0.0;
    dMat[5][0] = 0.0;  dMat[5][1] = 0.0;  dMat[5][2] = 0.0;  dMat[5][3] = 0.0;  dMat[5][4] = 0.0;  dMat[5][5] = 0.0;
  }

}

void CFEMDielectricElastomer::ComputeStressTensorFEA(CElement *element, const CConfig *config, unsigned short iGauss) {

  for (unsigned short iDim = 0; iDim < MAXNDIM; ++iDim) {
    for (unsigned short jDim = 0; jDim < MAXNDIM; ++jDim) {
      stressTensor[iDim][jDim] = 0;
    }
  }
  AddMaxwellStress(element, config);
}

CFEMIdealDE::CFEMIdealDE(unsigned short valNDim, unsigned short valNVar,
                           const CConfig *config) : CFEANonlinearElasticity(valNDim, valNVar, config) {

  /* -- The formulation adopted for this material model has been described by:
   * --
   * -- Zhao, X. and Suo, Z., Method to analyze programmable deformation of
   * -- dielectric elastomer layers, Applied Physics Letters 93, 251902 (2008).
   * --
   * -- http://imechanica.org/node/4234
   */

  trbbar = 0.0;
  eg     = 0.0;
  eg23   = 0.0;
  ek     = 0.0;
  pr     = 0.0;

}

void CFEMIdealDE::ComputePlaneStressTerm(CElement *element, const CConfig *config, unsigned short iGauss) {

  SU2_MPI::Error("This material model cannot (yet) be used for plane stress.", CURRENT_FUNCTION);

}

void CFEMIdealDE::ComputeConstitutiveMatrix(CElement *element, const CConfig *config) {

  /* -- Zhao, X. and Suo, Z. (2008) (full reference in class constructor). ---*/

  if (nDim == 2){

    dMat[0][0] = eg23*(bMatIso[0][0]+trbbar)+ek;
    dMat[1][1] = eg23*(bMatIso[1][1]+trbbar)+ek;

    dMat[0][1] = -eg23*(bMatIso[0][0]+bMatIso[1][1]-trbbar)+ek;
    dMat[1][0] = -eg23*(bMatIso[0][0]+bMatIso[1][1]-trbbar)+ek;

    dMat[0][2] = eg23*bMatIso[0][1]/2.0;
    dMat[2][0] = eg23*bMatIso[0][1]/2.0;

    dMat[1][2] = eg23*bMatIso[0][1]/2.0;
    dMat[2][1] = eg23*bMatIso[0][1]/2.0;

    dMat[2][2] = eg*(bMatIso[0][0]+bMatIso[1][1])/2.0;

  }
  else {
    SU2_MPI::Error("This material model cannot be used for 3D yet.", CURRENT_FUNCTION);
  }

}

void CFEMIdealDE::ComputeStressTensorFEA(CElement *element, const CConfig *config, unsigned short iGauss) {

  /* -- Zhao, X. and Suo, Z. (2008) (full reference in class constructor). ---*/

  unsigned short iVar, jVar;

  /*--- Compute the isochoric deformation gradient Fbar and left Cauchy-Green tensor bbar ---*/
  ComputeIsochoricFB();

  // Stress terms

  trbbar = (bMatIso[0][0] + bMatIso[1][1] + bMatIso[2][2]) / 3.0;
  eg = mu / jF;
  ek = kappa * (2.0 * jF - 1.0);
  pr = kappa * (jF - 1.0);
  eg23 = 2.0 * eg / 3.0;

  const su2double thermalStress = thermalStressTerm * (element->GetTemperature(iGauss) - referenceTemperature);

  for (iVar = 0; iVar < 3; iVar++){
    for (jVar = 0; jVar < 3; jVar++) {
      const su2double dij = Deltaij(iVar, jVar);
      stressTensor[iVar][jVar] = eg * ( bMatIso[iVar][jVar] - dij * trbbar) + dij * (pr + thermalStress);
    }
  }

}
