/*!
 * \file CFEANonlinearElasticity.cpp
 * \brief This file contains the routines for setting the tangent matrix and
 *        residual of a FEM nonlinear elastic structural problem.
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

#include "../../../include/numerics/elasticity/CFEANonlinearElasticity.hpp"


CFEANonlinearElasticity::CFEANonlinearElasticity(unsigned short valNDim, unsigned short valNVar,
                                   const CConfig *config) : CFEAElasticity(valNDim, valNVar, config) {

  nearlyIncompressible = (config->GetMaterialCompressibility() == StructCompress::NEARLY_INCOMP);

  jF = 1.0;
  f33 = 1.0;

  maxwellStress = config->GetDEEffects();

  keDE = 0.0;
  nElectricField = 0;
  nDimElectricField = 0;

  if (maxwellStress) {

    const su2double *electricFieldDir = config->GetElectricFieldDir();
    unsigned short iVar, iDim;
    su2double refEfieldMod;

    // Initialize value of the electric field in the reference configuration
    eFieldModRef = 0.0;

    keDE = config->GetElectricConstant(0);

    nDimElectricField = config->GetnDimElectricField();

    if (nDim != nDimElectricField) {
      SU2_MPI::Error("The electric field dimensions do not agree with the geometry.", CURRENT_FUNCTION);
    }

    /*--- DV_Val: Vector to store the value of the design variable. ---*/

    nElectricField = config->GetnElectricField();

    /*--- We initialize the modulus ---*/
    refEfieldMod = 0.0;
    /*--- Normalize the electric field vector ---*/
    for (iDim = 0; iDim < nDimElectricField; iDim++) {
      refEfieldMod += electricFieldDir[iDim]*electricFieldDir[iDim];
    }
    refEfieldMod = sqrt(refEfieldMod);

    if (refEfieldMod == 0) {
      SU2_MPI::Error("The electric field has not been defined.", CURRENT_FUNCTION);
    }

    /*--- Initialize pointer for the electric field ---*/
    eFieldRefUnit.reset(new su2double[nDimElectricField]);
    /*--- Assign values to the auxiliary Electric_Field structure ---*/
    for (iDim = 0; iDim < nDimElectricField; iDim++) {
      eFieldRefUnit[iDim] = electricFieldDir[iDim]/refEfieldMod;
    }

    /*--- Auxiliary vector for hosting the electric field modulus in the reference configuration ---*/
    eFieldRefMod.reset(new su2double[nElectricField]);
    for (iVar = 0; iVar < nElectricField; iVar++)
      eFieldRefMod[iVar] = config->GetElectricFieldMod(iVar);

    /*--- Auxiliary vector for computing the electric field in the current configuration ---*/
    eFieldCurrUnit.reset(new su2double[nDimElectricField]);
    for (iDim = 0; iDim < nDimElectricField; iDim++) {
      eFieldCurrUnit[iDim] = 0.0;
    }

    /*--- Auxiliary vector for storing the electric field constant ---*/
    unsigned short nElectricConstant = config->GetnElectricConstant();
    keDEI.reset(new su2double[nElectricField]);

    if (nElectricConstant == nElectricField)
      for (iVar = 0; iVar < nElectricField; iVar++) keDEI[iVar] = config->GetElectricConstant(iVar);
    else
      for (iVar = 0; iVar < nElectricField; iVar++) keDEI[iVar] = config->GetElectricConstant(0);

    switch (config->GetDVFEA()) {
      case YOUNG_MODULUS:
      case POISSON_RATIO:
      case DENSITY_VAL:
      case DEAD_WEIGHT:
      case ELECTRIC_FIELD:
        break;
      default:
        switch (config->GetDirectDiff()){
          case D_EFIELD:
            SU2_TYPE::SetDerivative(eFieldRefMod[config->GetnIDDV()],1.0);
            break;
          default:
            break;
        }
        break;
    }
  }
}

void CFEANonlinearElasticity::ComputeTangentMatrix(CElement *element, const CConfig *config) {

  unsigned short iVar, jVar, kVar;
  unsigned short iGauss;
  unsigned short iNode, jNode;
  unsigned short iDim;

  su2double auxMatrixKc[MAXNDIM][DIM_STRAIN_3D] = {};
  su2double auxMatrixKs[MAXNDIM] = {};
  su2double baMat[DIM_STRAIN_3D][MAXNDIM] = {}, bbMat[DIM_STRAIN_3D][MAXNDIM] = {};

  /*--- TODO: Initialize values for the material model considered ---*/
//  cout << "PROPERTY: " << element->Get_iProp() << " and DV " << element->Get_iDV() << endl;
  SetElementProperties(element, config);
  if (maxwellStress) SetElectricProperties(element, config);

  /*--- Register pre-accumulation inputs, material props and nodal coords ---*/
  AD::StartPreacc();
  AD::SetPreaccIn(e);
  AD::SetPreaccIn(nu);
  if (maxwellStress) {
    AD::SetPreaccIn(eFieldModRef);
    AD::SetPreaccIn(keDE);
  }
  element->SetPreaccInCoords();
  /*--- Recompute Lame parameters as they depend on the material properties ---*/
  ComputeLameParameters();

  /*--- Restarts the element to avoid adding over previous results. --*/
  element->ClearElement();
  element->ComputeGradLinear();
  element->ComputeGradNonLinear();

  const auto nNode = element->GetnNodes();
  const auto nGauss = element->GetnGaussPoints();
  const auto bDim = (nDim == 2) ? DIM_STRAIN_2D : DIM_STRAIN_3D;

  /*--- Full integration of the constitutive and stress term ---*/

  for (iGauss = 0; iGauss < nGauss; iGauss++) {

    const su2double weight = element->GetWeight(iGauss);
    const su2double jacX = element->GetJacCur(iGauss);

    /*--- Initialize the deformation gradient for each Gauss Point ---*/

    for (iVar = 0; iVar < MAXNDIM; iVar++) {
      for (jVar = 0; jVar < MAXNDIM; jVar++) {
        fMat[iVar][jVar] = 0;
      }
    }

    /*--- Retrieve the values of the gradients of the shape functions for each node ---*/
    /*--- This avoids repeated operations ---*/

    su2double gradNiRefMat[NNODES_3D][MAXNDIM] = {};
    su2double gradNiCurrMat[NNODES_3D][MAXNDIM] = {};
    su2double currentCoord[NNODES_3D][MAXNDIM] = {};

    for (iNode = 0; iNode < nNode; iNode++) {

      for (iDim = 0; iDim < nDim; iDim++) {
        gradNiRefMat[iNode][iDim] = element->GetGradNiRef(iNode,iGauss,iDim);
        gradNiCurrMat[iNode][iDim] = element->GetGradNiCur(iNode,iGauss,iDim);
        currentCoord[iNode][iDim] = element->GetCurrCoord(iNode, iDim);
      }

      /*--- Compute the deformation gradient ---*/

      for (iVar = 0; iVar < nDim; iVar++) {
        for (jVar = 0; jVar < nDim; jVar++) {
          fMat[iVar][jVar] += currentCoord[iNode][iVar]*gradNiRefMat[iNode][jVar];
        }
      }
    }

    if (nDim == 2) {
      if (planeStress) {
        // Compute the value of the term 33 for the deformation gradient
        ComputePlaneStressTerm(element, config, iGauss);
        fMat[2][2] = f33;
      }
      else { // plane strain
        fMat[2][2] = 1.0;
      }
    }

    /*--- Determinant of F --> Jacobian of the transformation ---*/

    ComputeJF();

    /*--- Compute the left Cauchy deformation tensor ---*/

    ComputeLeftCauchyGreenTensor();

    /*--- Compute the constitutive matrix ---*/

    ComputeStressTensorFEA(element, config, iGauss);
//    if (maxwell_stress) Add_MaxwellStress(element, config);
    ComputeConstitutiveMatrix(element, config);


    for (iNode = 0; iNode < nNode; iNode++) {

      /*--------------------------------------------------------------------------------*/
      /*---------------------------- NODAL STRESS TERM ---------------------------------*/
      /*--------------------------------------------------------------------------------*/
        /*--- Compute the nodal stress term for each gaussian point and for each node, ---*/
        /*--- and add it to the element structure to be retrieved from the solver      ---*/

      su2double kAuxTA[MAXNDIM] = {};
      for (iVar = 0; iVar < nDim; iVar++) {
        for (jVar = 0; jVar < nDim; jVar++) {
          kAuxTA[iVar] += weight * stressTensor[iVar][jVar] * gradNiCurrMat[iNode][jVar] * jacX;
        }
      }

      element->AddKtA(iNode, kAuxTA);

      /*--------------------------------------------------------------------------------*/
      /*----------------------- CONSTITUTIVE AND STRESS TERM ---------------------------*/
      /*--------------------------------------------------------------------------------*/

      FillBMat(iNode, gradNiCurrMat, baMat);

      /*--- Compute the BT.D Matrix ---*/

      for (iVar = 0; iVar < nDim; iVar++) {
        for (jVar = 0; jVar < bDim; jVar++) {
          auxMatrixKc[iVar][jVar] = 0.0;
          for (kVar = 0; kVar < bDim; kVar++) {
            auxMatrixKc[iVar][jVar] += baMat[kVar][iVar]*dMat[kVar][jVar];
          }
        }
      }

        /*--- Compute the BT.D Matrix ---*/

      for (iVar = 0; iVar < nDim; iVar++) {
        auxMatrixKs[iVar] = 0.0;
        for (jVar = 0; jVar < nDim; jVar++) {
          auxMatrixKs[iVar] += gradNiCurrMat[iNode][jVar]*stressTensor[jVar][iVar]; // DOUBLE CHECK
        }
      }

      /*--- Assumming symmetry ---*/
      for (jNode = iNode; jNode < nNode; jNode++) {
        FillBMat(jNode, gradNiCurrMat, bbMat);

        /*--- kAuxAb is the term for the constitutive part of the tangent matrix ---*/
        su2double kAuxAb[MAXNDIM][MAXNDIM] = {};
        for (iVar = 0; iVar < nDim; iVar++) {
          for (jVar = 0; jVar < nDim; jVar++) {
            for (kVar = 0; kVar < bDim; kVar++) {
              kAuxAb[iVar][jVar] += weight * auxMatrixKc[iVar][kVar] * bbMat[kVar][jVar] * jacX;
            }
          }
        }

        /*--- ksAuxAb is the term for the constitutive part of the tangent matrix ---*/
        su2double ksAuxAb = 0.0;
        for (iVar = 0; iVar < nDim; iVar++) {
          ksAuxAb += weight * auxMatrixKs[iVar] * gradNiCurrMat[jNode][iVar] * jacX;
        }

        element->AddKab(iNode, jNode, kAuxAb);
        element->AddKsAb(iNode, jNode, ksAuxAb);
        /*--- Symmetric terms --*/
        if (iNode != jNode) {
          element->AddKabT(jNode, iNode, kAuxAb);
          element->AddKsAb(jNode, iNode, ksAuxAb);
        }

      }

    }

  }

  /*--- Register the stress residual as preaccumulation output ---*/
  element->SetPreaccOutKtA();
  AD::EndPreacc();

}

void CFEANonlinearElasticity::ComputeNodalStressTerm(CElement *element, const CConfig *config) {

  unsigned short iVar, jVar;
  unsigned short iGauss;
  unsigned short iNode;
  unsigned short iDim;

  /*--- TODO: Initialize values for the material model considered ---*/
  SetElementProperties(element, config);
  if (maxwellStress) SetElectricProperties(element, config);

  /*--- Register pre-accumulation inputs, material props and nodal coords ---*/
  AD::StartPreacc();
  AD::SetPreaccIn(e);
  AD::SetPreaccIn(nu);
  if (maxwellStress) {
    AD::SetPreaccIn(eFieldModRef);
    AD::SetPreaccIn(keDE);
  }
  element->SetPreaccInCoords();
  /*--- Recompute Lame parameters as they depend on the material properties ---*/
  ComputeLameParameters();

  /*-----------------------------------------------------------*/

  element->ClearElement();       /*--- Restarts the element to avoid adding over previous results. --*/
  element->ComputeGradLinear(); /*--- TODO: Check if we can take this out so we don't have to do it twice. ---*/
  element->ComputeGradNonLinear();

  const auto nNode = element->GetnNodes();
  const auto nGauss = element->GetnGaussPoints();

  /*--- Full integration of the nodal stress ---*/

  for (iGauss = 0; iGauss < nGauss; iGauss++) {

    const su2double weight = element->GetWeight(iGauss);
    const su2double jacX = element->GetJacCur(iGauss);

    /*--- Initialize the deformation gradient for each Gauss Point ---*/

    for (iVar = 0; iVar < MAXNDIM; iVar++) {
      for (jVar = 0; jVar < MAXNDIM; jVar++) {
        fMat[iVar][jVar] = 0;
      }
    }

    /*--- Retrieve the values of the gradients of the shape functions for each node ---*/
    /*--- This avoids repeated operations ---*/

    su2double gradNiRefMat[NNODES_3D][MAXNDIM] = {};
    su2double gradNiCurrMat[NNODES_3D][MAXNDIM] = {};
    su2double currentCoord[NNODES_3D][MAXNDIM] = {};

    for (iNode = 0; iNode < nNode; iNode++) {

      for (iDim = 0; iDim < nDim; iDim++) {
        gradNiRefMat[iNode][iDim] = element->GetGradNiRef(iNode,iGauss,iDim);
        gradNiCurrMat[iNode][iDim] = element->GetGradNiCur(iNode,iGauss,iDim);
        currentCoord[iNode][iDim] = element->GetCurrCoord(iNode, iDim);
      }

      /*--- Compute the deformation gradient ---*/

      for (iVar = 0; iVar < nDim; iVar++) {
        for (jVar = 0; jVar < nDim; jVar++) {
          fMat[iVar][jVar] += currentCoord[iNode][iVar]*gradNiRefMat[iNode][jVar];
        }
      }
    }

    if (nDim == 2) {
      if (planeStress) {
        // Compute the value of the term 33 for the deformation gradient
        ComputePlaneStressTerm(element, config, iGauss);
        fMat[2][2] = f33;
      }
      else { // plane strain
        fMat[2][2] = 1.0;
      }
    }

    /*--- Determinant of F --> Jacobian of the transformation ---*/

    ComputeJF();

    /*--- Compute the left Cauchy deformation tensor ---*/

    ComputeLeftCauchyGreenTensor();

    /*--- Compute the stress tensor ---*/

    ComputeStressTensorFEA(element, config, iGauss);
//    if (maxwell_stress) Add_MaxwellStress(element, config);

    for (iNode = 0; iNode < nNode; iNode++) {

      /*--- Compute the nodal stress term for each gaussian point and for each node, ---*/
      /*--- and add it to the element structure to be retrieved from the solver      ---*/

      su2double kAuxTA[MAXNDIM] = {};
      for (iVar = 0; iVar < nDim; iVar++) {
        for (jVar = 0; jVar < nDim; jVar++) {
          kAuxTA[iVar] += weight * stressTensor[iVar][jVar] * gradNiCurrMat[iNode][jVar] * jacX;
        }
      }

      element->AddKtA(iNode, kAuxTA);

    }

  }

  /*--- Register the stress residual as preaccumulation output ---*/
  element->SetPreaccOutKtA();
  AD::EndPreacc();

}

void CFEANonlinearElasticity::AddMaxwellStress(CElement *element, const CConfig *config) {

  //  Adds the Maxwell stress to the output of the stress Sxx, Syy, Szz, SVM...

  su2double e0 = 0.0, e1 = 0.0, e2 = 0.0;
  su2double e02 = 0.0, e12 = 0.0, e22 = 0.0;
  su2double e23 = 0.0;

  su2double fmTMat[MAXNDIM][MAXNDIM] = {};
  ComputeFmTMat(fMat, jF, fmTMat);

  for (unsigned short iDim = 0; iDim < nDim; iDim++){
    eFieldCurrUnit[iDim] = 0.0;
    for (unsigned short jDim = 0; jDim < nDim; jDim++){
      eFieldCurrUnit[iDim] += fmTMat[iDim][jDim] * eFieldRefUnit[jDim];
    }
  }

  e0 = eFieldModRef*eFieldCurrUnit[0];         e02 = pow(e0,2);
  e1 = eFieldModRef*eFieldCurrUnit[1];         e12 = pow(e1,2);
  if (nDim == 3) {e2 = eFieldModRef*eFieldCurrUnit[2]; e22 = pow(e2,2);}

  e23 = e02+e12+e22;

  stressTensor[0][0] += keDE*(e02-0.5*e23);  stressTensor[0][1] += keDE*e0*e1;           stressTensor[0][2] += keDE*e0*e2;
  stressTensor[1][0] += keDE*e1*e0;           stressTensor[1][1] += keDE*(e12-0.5*e23);  stressTensor[1][2] += keDE*e1*e2;
  stressTensor[2][0] += keDE*e2*e0;           stressTensor[2][1] += keDE*e2*e1;           stressTensor[2][2] += keDE*(e22-0.5*e23);

}

void CFEANonlinearElasticity::SetElectricProperties(const CElement *element, const CConfig *config) {

  // Set the modulus of the electric field in the current element
  /*--- These variables are set as preaccumulation inputs in Compute_Tangent_Matrix and
  Compute_NodalStress_Term, if you add variables here be sure to register them in those routines too. ---*/
  eFieldModRef = eFieldRefMod[element->GetIDe()];
  keDE = keDEI[element->GetIDe()];

  switch (config->GetDVFEA()) {
    case ELECTRIC_FIELD:
      eFieldModRef   = dvVal[element->GetIDV()] * eFieldModRef;
      break;
  }

}

void CFEANonlinearElasticity::ComputeIsochoricFB() {

  const su2double jFIso = pow(jF,-0.333333333333333);

  // Isochoric deformation tensor
  su2double fMatIso[MAXNDIM][MAXNDIM];
  for (unsigned short iVar = 0; iVar < MAXNDIM; iVar++) {
    for (unsigned short jVar = 0; jVar < MAXNDIM; jVar++) {
      fMatIso[iVar][jVar] = fMat[iVar][jVar] * jFIso;
    }
  }

  // Isochoric left Cauchy-Green tensor
  for (unsigned short iVar = 0; iVar < MAXNDIM; iVar++) {
    for (unsigned short jVar = 0; jVar < MAXNDIM; jVar++) {
      bMatIso[iVar][jVar] = 0.0;
      for (unsigned short kVar = 0; kVar < MAXNDIM; kVar++) {
        bMatIso[iVar][jVar] += fMatIso[iVar][kVar]*fMatIso[jVar][kVar];
      }
    }
  }

}

void CFEANonlinearElasticity::AssignCijklDMat() {

  if (nDim == 2) {
    dMat[0][0] = cijkl[0][0][0][0];
    dMat[1][1] = cijkl[1][1][1][1];

    dMat[0][1] = cijkl[0][0][1][1];
    dMat[1][0] = cijkl[1][1][0][0];

    dMat[0][2] = cijkl[0][0][0][1];
    dMat[2][0] = cijkl[1][0][0][0];

    dMat[1][2] = cijkl[1][1][0][1];
    dMat[2][1] = cijkl[1][0][1][1];

    dMat[2][2] = cijkl[0][1][0][1];
  } else {
    dMat[0][0] = cijkl[0][0][0][0];
    dMat[1][1] = cijkl[1][1][1][1];
    dMat[2][2] = cijkl[2][2][2][2];
    dMat[3][3] = cijkl[0][1][0][1];
    dMat[4][4] = cijkl[0][2][0][2];
    dMat[5][5] = cijkl[1][2][1][2];

    dMat[0][1] = cijkl[0][0][1][1];
    dMat[0][2] = cijkl[0][0][2][2];
    dMat[0][3] = cijkl[0][0][0][1];
    dMat[0][4] = cijkl[0][0][0][2];
    dMat[0][5] = cijkl[0][0][1][2];

    dMat[1][2] = cijkl[1][1][2][2];
    dMat[1][3] = cijkl[1][1][0][1];
    dMat[1][4] = cijkl[1][1][0][2];
    dMat[1][5] = cijkl[1][1][1][2];

    dMat[2][3] = cijkl[2][2][0][1];
    dMat[2][4] = cijkl[2][2][0][2];
    dMat[2][5] = cijkl[2][2][1][2];

    dMat[3][4] = cijkl[0][1][0][2];
    dMat[3][5] = cijkl[0][1][1][2];

    dMat[4][5] = cijkl[0][2][1][2];

    for (unsigned short jVar = 0; jVar < 6; jVar++){
      for (unsigned short iVar = 0; iVar < jVar; iVar++){
        dMat[jVar][iVar] = dMat[iVar][jVar];
      }
    }

  }

}

su2double CFEANonlinearElasticity::ComputeAveragedNodalStress(CElement *element, const CConfig *config) {

  unsigned short iVar, jVar;
  unsigned short iGauss;
  unsigned short iDim, iNode;

  su2double avgStress[DIM_STRAIN_3D] = {};

  /*--- TODO: Initialize values for the material model considered ---*/
  SetElementProperties(element, config);
  if (maxwellStress) SetElectricProperties(element, config);
  /*-----------------------------------------------------------*/

  /*--- Register pre-accumulation inputs ---*/
  /*--- WARNING: Outputs must be registered outside of this method, this allows more
   * flexibility in selecting what is captured by AD, capturing the entire stress
   * tensor would use more memory than that used by the stress residuals. ---*/
  AD::StartPreacc();
  AD::SetPreaccIn(e);
  AD::SetPreaccIn(nu);
  if (maxwellStress) {
    AD::SetPreaccIn(eFieldModRef);
    AD::SetPreaccIn(keDE);
  }
  element->SetPreaccInCoords();
  /*--- Recompute Lame parameters as they depend on the material properties ---*/
  ComputeLameParameters();

  element->ClearStress();
  element->ClearElement(); /*--- Restarts the element to avoid adding over previous results. ---*/
  element->ComputeGradLinear();
  element->ComputeGradNonLinear();

  const auto nNode = element->GetnNodes();
  const auto nGauss = element->GetnGaussPoints();

  /*--- Computation of the deformation gradient ---*/

  for (iGauss = 0; iGauss < nGauss; iGauss++) {

    const su2double weight = element->GetWeight(iGauss);
    const su2double jacX = element->GetJacCur(iGauss);

    /*--- Initialize the deformation gradient for each Gauss Point ---*/

    for (iVar = 0; iVar < MAXNDIM; iVar++) {
      for (jVar = 0; jVar < MAXNDIM; jVar++) {
        fMat[iVar][jVar] = 0;
      }
    }

    /*--- Retrieve the values of the gradients of the shape functions for each node ---*/
    /*--- This avoids repeated operations ---*/

    su2double gradNiRefMat[NNODES_3D][MAXNDIM] = {};
    su2double gradNiCurrMat[NNODES_3D][MAXNDIM] = {};
    su2double currentCoord[NNODES_3D][MAXNDIM] = {};

    for (iNode = 0; iNode < nNode; iNode++) {

      for (iDim = 0; iDim < nDim; iDim++) {
        currentCoord[iNode][iDim] = element->GetCurrCoord(iNode,iDim);
        gradNiRefMat[iNode][iDim] = element->GetGradNiRef(iNode,iGauss,iDim);
        gradNiCurrMat[iNode][iDim] = element->GetGradNiCur(iNode,iGauss,iDim);
      }

      /*--- Compute the deformation gradient ---*/

      for (iVar = 0; iVar < nDim; iVar++) {
        for (jVar = 0; jVar < nDim; jVar++) {
          fMat[iVar][jVar] += currentCoord[iNode][iVar]*gradNiRefMat[iNode][jVar];
        }
      }
    }

    if (nDim == 2) {
      if (planeStress) {
        // Compute the value of the term 33 for the deformation gradient
        ComputePlaneStressTerm(element, config, iGauss);
        fMat[2][2] = f33;
      } else {
        // Plane strain
        fMat[2][2] = 1.0;
      }
    }

    /*--- Determinant of F --> Jacobian of the transformation ---*/

    ComputeJF();

    /*--- Compute the left Cauchy deformation tensor ---*/

    ComputeLeftCauchyGreenTensor();

    /*--- Compute the stress tensor ---*/

    ComputeStressTensorFEA(element, config, iGauss);
    if (maxwellStress) AddMaxwellStress(element, config);

    avgStress[0] += stressTensor[0][0] / nGauss;
    avgStress[1] += stressTensor[1][1] / nGauss;
    avgStress[2] += stressTensor[0][1] / nGauss;
    avgStress[3] += stressTensor[2][2] / nGauss;
    if (nDim == 3) {
      avgStress[4] += stressTensor[0][2] / nGauss;
      avgStress[5] += stressTensor[1][2] / nGauss;
    }

    for (iNode = 0; iNode < nNode; iNode++) {

      /*--- Compute the nodal stress term for each gaussian point and for each node, ---*/
      /*--- and add it to the element structure to be retrieved from the solver      ---*/

      su2double kAuxTA[MAXNDIM] = {};
      for (iVar = 0; iVar < nDim; iVar++) {
        for (jVar = 0; jVar < nDim; jVar++) {
          kAuxTA[iVar] += weight * stressTensor[iVar][jVar] * gradNiCurrMat[iNode][jVar] * jacX;
        }
      }

      element->AddKtA(iNode, kAuxTA);

      /*--- Compute the average nodal stresses for each node ---*/

      su2double niExtrap = element->GetNiExtrap(iNode, iGauss);

      element->AddNodalStress(iNode, 0, stressTensor[0][0] * niExtrap);
      element->AddNodalStress(iNode, 1, stressTensor[1][1] * niExtrap);
      element->AddNodalStress(iNode, 2, stressTensor[0][1] * niExtrap);
      element->AddNodalStress(iNode, 3, stressTensor[2][2] * niExtrap);
      if (nDim == 3) {
        element->AddNodalStress(iNode, 4, stressTensor[0][2] * niExtrap);
        element->AddNodalStress(iNode, 5, stressTensor[1][2] * niExtrap);
      }

    }

  }

  auto elStress = CFEAElasticity::VonMisesStress(nDim, avgStress);

  /*--- We only differentiate w.r.t. an avg VM stress for the element as
   * considering all nodal stresses would use too much memory. ---*/
  AD::SetPreaccOut(elStress);
  AD::EndPreacc();

  return elStress;
}
