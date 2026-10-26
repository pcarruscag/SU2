/*!
 * \file CFEALinearElasticity.cpp
 * \brief Classes for linear elasticity problems.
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

#include "../../../include/numerics/elasticity/CFEALinearElasticity.hpp"


CFEALinearElasticity::CFEALinearElasticity(unsigned short valNDim, unsigned short valNVar,
                                           const CConfig *config) : CFEAElasticity(valNDim, valNVar, config) {
  if (nDim == 2)
    nodalDisplacement.resize(NNODES_2D,nDim);
  else
    nodalDisplacement.resize(NNODES_3D,nDim);
}

void CFEALinearElasticity::ComputeTangentMatrix(CElement *element, const CConfig *config) {

  unsigned short iVar, jVar, kVar;
  unsigned short iGauss;
  unsigned short iNode, jNode;
  unsigned short iDim;

  su2double auxMatrix[MAXNDIM][DIM_STRAIN_3D] = {};
  su2double baMat[DIM_STRAIN_3D][MAXNDIM] = {}, bbMat[DIM_STRAIN_3D][MAXNDIM] = {};

  /*--- Set element properties and recompute the constitutive matrix, this is needed
        for multiple material cases and for correct differentiation ---*/
  SetElementProperties(element, config);

  /*--- Register pre-accumulation inputs, material props and nodal coords ---*/
  AD::StartPreacc();
  AD::SetPreaccIn(e);
  AD::SetPreaccIn(nu);
  element->SetPreaccInCoords();
  /*--- Recompute Lame parameters as they depend on the material properties ---*/
  ComputeLameParameters();

  ComputeConstitutiveMatrix(element, config);

  /*--- Restart the element: avoids adding over previous results in other elements --*/
  element->ClearElement();
  element->ComputeGradLinear();
  const auto nNode = element->GetnNodes();
  const auto nGauss = element->GetnGaussPoints();
  const auto bDim = (nDim == 2) ? DIM_STRAIN_2D : DIM_STRAIN_3D;

  for (iGauss = 0; iGauss < nGauss; iGauss++) {

    const su2double weight = element->GetWeight(iGauss);
    const su2double jacX = element->GetJacRef(iGauss);

    /*--- Retrieve the values of the gradients of the shape functions for each node ---*/
    /*--- This avoids repeated operations ---*/
    su2double gradNiRefMat[NNODES_3D][MAXNDIM] = {};
    for (iNode = 0; iNode < nNode; iNode++) {
      for (iDim = 0; iDim < nDim; iDim++) {
        gradNiRefMat[iNode][iDim] = element->GetGradNiRef(iNode,iGauss,iDim);
      }
    }

    const su2double thermalStress = thermalStressTerm * (element->GetTemperature(iGauss) - referenceTemperature);

    for (iNode = 0; iNode < nNode; iNode++) {

      su2double kAuxTA[MAXNDIM] = {};
      for (iVar = 0; iVar < nDim; iVar++) {
        kAuxTA[iVar] += weight * thermalStress * gradNiRefMat[iNode][iVar] * jacX;
      }
      element->AddKtA(iNode, kAuxTA);

      FillBMat(iNode, gradNiRefMat, baMat);

      /*--- Compute the BT.D Matrix ---*/

      for (iVar = 0; iVar < nDim; iVar++) {
        for (jVar = 0; jVar < bDim; jVar++) {
          auxMatrix[iVar][jVar] = 0.0;
          for (kVar = 0; kVar < bDim; kVar++) {
            auxMatrix[iVar][jVar] += baMat[kVar][iVar]*dMat[kVar][jVar];
          }
        }
      }

      /*--- Assumming symmetry ---*/
      for (jNode = iNode; jNode < nNode; jNode++) {
        FillBMat(jNode, gradNiRefMat, bbMat);

        su2double kAuxAb[MAXNDIM][MAXNDIM] = {};
        for (iVar = 0; iVar < nDim; iVar++) {
          for (jVar = 0; jVar < nDim; jVar++) {
            for (kVar = 0; kVar < bDim; kVar++) {
              kAuxAb[iVar][jVar] += weight * auxMatrix[iVar][kVar] * bbMat[kVar][jVar] * jacX;
            }
          }
        }

        element->AddKab(iNode, jNode, kAuxAb);
        /*--- Symmetric terms --*/
        if (iNode != jNode) {
          element->AddKabT(jNode, iNode, kAuxAb);
        }

      }

    }

  }

  /*--- Compute residual ---*/
  for (iNode = 0; iNode<nNode; ++iNode) {
    for (jNode = 0; jNode<nNode; ++jNode) {
      const su2double *kab = element->GetKab(iNode,jNode);

      su2double resAux[MAXNDIM] = {};
      for (iVar = 0; iVar < nVar; iVar++) {
        for (jVar = 0; jVar < nVar; jVar++) {
          resAux[iVar] += kab[iVar*nVar+jVar] *
              (element->GetCurrCoord(jNode,jVar) - element->GetRefCoord(jNode,jVar));
        }
      }
      element->AddKtA(iNode, resAux);
    }
  }

  /*--- Register the stress residual as preaccumulation output ---*/
  element->SetPreaccOutKtA();
  AD::EndPreacc();
}


void CFEALinearElasticity::ComputeConstitutiveMatrix(CElement *elementContainer, const CConfig *config) {

  /*--- Compute the d Matrix (for plane stress and 2-d)---*/

  if (nDim == 2) {
    if (planeStress) {
      su2double d = e / (1 - nu * nu);
      dMat[0][0] = d;        dMat[0][1] = nu * d;  dMat[0][2] = 0.0;
      dMat[1][0] = nu * d;   dMat[1][1] = d;       dMat[1][2] = 0.0;
      dMat[2][0] = 0.0;      dMat[2][1] = 0.0;     dMat[2][2] = (1 - nu) * d / 2;
    } else {
      dMat[0][0] = lambda + 2.0*mu;  dMat[0][1] = lambda;           dMat[0][2] = 0.0;
      dMat[1][0] = lambda;           dMat[1][1] = lambda + 2.0*mu;  dMat[1][2] = 0.0;
      dMat[2][0] = 0.0;              dMat[2][1] = 0.0;              dMat[2][2] = mu;
    }
  } else {
    su2double lbda2Mu = lambda + 2.0*mu;

    dMat[0][0] = lbda2Mu;  dMat[0][1] = lambda;    dMat[0][2] = lambda;    dMat[0][3] = 0.0;  dMat[0][4] = 0.0;  dMat[0][5] = 0.0;
    dMat[1][0] = lambda;    dMat[1][1] = lbda2Mu;  dMat[1][2] = lambda;    dMat[1][3] = 0.0;  dMat[1][4] = 0.0;  dMat[1][5] = 0.0;
    dMat[2][0] = lambda;    dMat[2][1] = lambda;    dMat[2][2] = lbda2Mu;  dMat[2][3] = 0.0;  dMat[2][4] = 0.0;  dMat[2][5] = 0.0;
    dMat[3][0] = 0.0;       dMat[3][1] = 0.0;       dMat[3][2] = 0.0;       dMat[3][3] = mu;   dMat[3][4] = 0.0;  dMat[3][5] = 0.0;
    dMat[4][0] = 0.0;       dMat[4][1] = 0.0;       dMat[4][2] = 0.0;       dMat[4][3] = 0.0;  dMat[4][4] = mu;   dMat[4][5] = 0.0;
    dMat[5][0] = 0.0;       dMat[5][1] = 0.0;       dMat[5][2] = 0.0;       dMat[5][3] = 0.0;  dMat[5][4] = 0.0;  dMat[5][5] = mu;
  }

}


su2double CFEALinearElasticity::ComputeAveragedNodalStress(CElement *element, const CConfig *config) {

  unsigned short iVar, jVar;
  unsigned short iGauss;
  unsigned short iNode;
  unsigned short iDim;

  su2double avgStress[DIM_STRAIN_3D] = {};
  su2double baMat[DIM_STRAIN_3D][MAXNDIM] = {};

  /*--- Set element properties and recompute the constitutive matrix, this is needed
        for multiple material cases and for correct differentiation ---*/
  SetElementProperties(element, config);

  /*--- Register pre-accumulation inputs ---*/
  AD::StartPreacc();
  AD::SetPreaccIn(e);
  AD::SetPreaccIn(nu);
  element->SetPreaccInCoords();
  /*--- Recompute Lame parameters as they depend on the material properties ---*/
  ComputeLameParameters();

  ComputeConstitutiveMatrix(element, config);

  /*--- Clears the stress in the element to avoid adding over previous results. --*/
  element->ClearStress();
  element->ComputeGradLinear();

  const auto nNode = element->GetnNodes();
  const auto nGauss = element->GetnGaussPoints();
  const auto bDim = (nDim == 2) ? DIM_STRAIN_2D : DIM_STRAIN_3D;

  for (iGauss = 0; iGauss < nGauss; iGauss++) {

    /*--- Retrieve the values of the gradients of the shape functions for each node ---*/
    /*--- This avoids repeated operations ---*/
    su2double gradNiRefMat[NNODES_3D][MAXNDIM] = {};
    for (iNode = 0; iNode < nNode; iNode++) {
      for (iDim = 0; iDim < nDim; iDim++) {
        gradNiRefMat[iNode][iDim] = element->GetGradNiRef(iNode,iGauss,iDim);
        nodalDisplacement[iNode][iDim] = element->GetCurrCoord(iNode, iDim) - element->GetRefCoord(iNode, iDim);
      }
    }

    /*--- Compute the strain Vector as B*u ---*/
    su2double strain[DIM_STRAIN_3D] = {};

    for (iNode = 0; iNode < nNode; iNode++) {
      FillBMat(iNode, gradNiRefMat, baMat);

      for (iVar = 0; iVar < bDim; iVar++) {
        for (jVar = 0; jVar < nDim; jVar++) {
          strain[iVar] += baMat[iVar][jVar]*nodalDisplacement[iNode][jVar];
        }
      }
    }

    /*--- Compute the stress Vector as D*epsilon + thermal stress ---*/

    su2double stress[DIM_STRAIN_3D] = {0.0};

    const su2double thermalStress = thermalStressTerm * (element->GetTemperature(iGauss) - referenceTemperature);

    for (iVar = 0; iVar < bDim; iVar++) {
      for (jVar = 0; jVar < bDim; jVar++) {
        stress[iVar] += dMat[iVar][jVar]*strain[jVar];
      }
      if (iVar < nDim) stress[iVar] += thermalStress;
      avgStress[iVar] += stress[iVar] / nGauss;
    }

    if (nDim == 2 && config->GetElas2DFormulation() == Struct2dform::PLANE_STRAIN) {
      stress[3] = nu * (stress[0] + stress[1]) + (1 - 2 * nu) * thermalStress;
      avgStress[3] += stress[3] / nGauss;
    }

    /*--- If nDim is 3 and we compute it this way, the 3rd component is the Szz,
     *    while in the output it is the 4th component for practical reasons. ---*/
    if (nDim == 3) std::swap(stress[2], stress[3]);

    for (iNode = 0; iNode < nNode; iNode++) {
      su2double niExtrap = element->GetNiExtrap(iNode, iGauss);
      for (iVar = 0; iVar < DIM_STRAIN_3D; ++iVar) {
        element->AddNodalStress(iNode, iVar, stress[iVar] * niExtrap);
      }
    }

  }

  /*--- See note regarding output order above. ---*/
  if (nDim == 3) std::swap(avgStress[2], avgStress[3]);
  auto elStress = CFEAElasticity::VonMisesStress(nDim, avgStress);

  /*--- We only differentiate w.r.t. an avg VM stress for the element as
   * considering all nodal stresses would use too much memory. ---*/
  AD::SetPreaccOut(elStress);
  AD::EndPreacc();

  return elStress;
}


CFEAMeshElasticity::CFEAMeshElasticity(unsigned short valNDim, unsigned short valNVar,
                                       unsigned long nElem, const CConfig *config) :
                                       CFEALinearElasticity() {
  nDim = valNDim;
  nVar = valNVar;

  e = 1.0;
  nu = config->GetDeformPoissonRatio();
  ComputeLameParameters();

  switch (config->GetDeformStiffnessType()) {
  case INVERSE_VOLUME:
  case SOLID_WALL_DISTANCE:
    elementBased = true;
    break;
  case CONSTANT_STIFFNESS:
    elementBased = false;
    break;
  }

  if (elementBased){
    eI.reset(new su2double[nElem]);
    for (unsigned long iVar = 0; iVar < nElem; iVar++){
      eI[iVar] = e;
    }
  }

}
