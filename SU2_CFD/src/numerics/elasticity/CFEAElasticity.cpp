/*!
 * \file CFEAElasticity.cpp
 * \brief Base class for all elasticity problems.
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

#include "../../../include/numerics/elasticity/CFEAElasticity.hpp"
#include "../../../../Common/include/parallelization/omp_structure.hpp"
#include "../../../../Common/include/toolboxes/geometry_toolbox.hpp"


CFEAElasticity::CFEAElasticity(unsigned short valNDim, unsigned short valNVar,
                               const CConfig *config) : CNumerics() {

  nDim = valNDim;
  nVar = valNVar;

  bool pseudoStatic = config->GetPseudoStatic();

  unsigned short iVar;

  /*--- Initialize vector structures for multiple material definition ---*/
  const auto nProp = config->GetnElasticityMat();

  eI.reset(new su2double[nProp]);
  nuI.reset(new su2double[nProp]);
  rhoSI.reset(new su2double[nProp]);     // For inertial effects
  rhoSDLI.reset(new su2double[nProp]);  // For dead loads
  alphaI.reset(new su2double[nProp]);
  for (iVar = 0; iVar < nProp; iVar++) {
    eI[iVar] = config->GetElasticyMod(iVar);
    nuI[iVar] = config->GetPoissonRatio(iVar);
    rhoSDLI[iVar] = config->GetMaterialDensity(iVar);
    rhoSI[iVar] = pseudoStatic ? 0.0 : config->GetMaterialDensity(iVar);
    alphaI[iVar] = config->GetMaterialThermalExpansion(iVar);
  }

  // Initialization
  e   = eI[0];
  nu  = nuI[0];
  rhoS = rhoSI[0];
  rhoSDL = rhoSDLI[0];
  alpha = alphaI[0];
  referenceTemperature = config->GetMaterialReferenceTemperature();

  planeStress = (nDim == 2) && (config->GetElas2DFormulation() == Struct2dform::PLANE_STRESS);
  linear = config->GetGeometricConditions() == StructDeformation::SMALL;

  ComputeLameParameters();

  nDV = 0;
  switch (config->GetDVFEA()) {
    case YOUNG_MODULUS:
    case POISSON_RATIO:
    case DENSITY_VAL:
    case DEAD_WEIGHT:
    case ELECTRIC_FIELD:
      ReadDV(config);
      for (unsigned short iDV = 0; iDV < nDV; iDV++)
      if ((config->GetDirectDiff() == D_YOUNG) ||
          (config->GetDirectDiff() == D_POISSON) ||
          (config->GetDirectDiff() == D_RHO) ||
          (config->GetDirectDiff() == D_RHO_DL) ||
          (config->GetDirectDiff() == D_EFIELD)){
            SU2_TYPE::SetDerivative(dvVal[config->GetnIDDV()],1.0);
          }
      break;

    default:
      switch (config->GetDirectDiff()){
        case D_YOUNG:
          SU2_TYPE::SetDerivative(eI[config->GetnIDDV()],1.0);
          break;
        case D_POISSON:
          SU2_TYPE::SetDerivative(nuI[config->GetnIDDV()],1.0);
          break;
        case D_RHO:
          SU2_TYPE::SetDerivative(rhoSI[config->GetnIDDV()],1.0);
          break;
        case D_RHO_DL:
          SU2_TYPE::SetDerivative(rhoSDLI[config->GetnIDDV()],1.0);
          break;
      }

  }
}

void CFEAElasticity::ComputeMassMatrix(CElement *element, const CConfig *config) {

  /*--- Initialize values for the material model considered ---*/
  SetElementProperties(element, config);
  /*-----------------------------------------------------------*/

  unsigned short iGauss, nGauss;
  unsigned short iNode, jNode, nNode;

  su2double weight, jacX, valMab;

  /*--- Register pre-accumulation inputs, density and reference coords. ---*/
  AD::StartPreacc();
  AD::SetPreaccIn(rhoS);
  element->SetPreaccInCoords(false);

  element->ClearElement();       /*--- Restarts the element: avoids adding over previous results in other elements --*/
  element->ComputeGradLinear(); /*--- Need to compute the gradients to obtain the Jacobian ---*/

  nNode = element->GetnNodes();
  nGauss = element->GetnGaussPoints();

  for (iGauss = 0; iGauss < nGauss; iGauss++) {

    weight = element->GetWeight(iGauss);
    jacX = element->GetJacRef(iGauss);      /*--- The mass matrix is computed in the reference configuration ---*/

    /*--- Retrieve the values of the shape functions for each node ---*/
    /*--- This avoids repeated operations ---*/
    su2double niVec[NNODES_3D] = {};
    for (iNode = 0; iNode < nNode; iNode++) {
      niVec[iNode] = element->GetNi(iNode,iGauss);
    }

    for (iNode = 0; iNode < nNode; iNode++) {

      /*--- Assumming symmetry ---*/
      for (jNode = iNode; jNode < nNode; jNode++) {

        valMab = weight * niVec[iNode] * niVec[jNode] * jacX * rhoS;

        element->AddMab(iNode, jNode, valMab);
        /*--- Symmetric terms --*/
        if (iNode != jNode) {
          element->AddMab(jNode, iNode, valMab);
        }

      }

    }

  }

  /*--- Register the mass matrix as preaccumulation output. ---*/
  element->SetPreaccOutMab();
  AD::EndPreacc();

}


void CFEAElasticity::ComputeBodyForces(CElement *element, const CConfig *config) {

  const bool gravity = config->GetGravityForce();
  const bool bodyForce = config->GetBodyForce();
  const bool centrifugal = config->GetCentrifugalForce();

  /*--- Initialize values for the material model considered ---*/
  SetElementProperties(element, config);
  /*-----------------------------------------------------------*/

  /*--- Register pre-accumulation inputs, density and reference coords. ---*/
  AD::StartPreacc();
  AD::SetPreaccIn(rhoSDL);
  element->SetPreaccInCoords(false);

  std::array<su2double, 3> acceleration{};
  if (gravity) {
    /*--- For 2D problems, we assume gravity is in the -y direction,
    * and for 3D problems in the -z direction. ---*/
    acceleration[nDim - 1] = -STANDARD_GRAVITY;
  } else if (bodyForce) {
    for (auto iDim = 0u; iDim < nDim; iDim++) {
      acceleration[iDim] = config->GetBodyForceVector()[iDim];
    }
  }

  std::array<su2double, 3> center{}, omega{};
  if (centrifugal) {
    for (auto iDim = 0u; iDim < nDim; iDim++) {
      center[iDim] = config->GetMotionOrigin(iDim);
      omega[iDim] = config->GetRotationRate(iDim);
    }
  }
  element->ClearElement();       /*--- Restart the element to avoid adding over previous results. --*/
  element->ComputeGradLinear(); /*--- Need to compute the gradients to obtain the Jacobian. ---*/

  const auto nNode = element->GetnNodes();
  const auto nGauss = element->GetnGaussPoints();

  for (auto iGauss = 0u; iGauss < nGauss; iGauss++) {

    const auto weight = element->GetWeight(iGauss);
    /*--- The dead load is computed in the reference configuration ---*/
    const auto jacX = element->GetJacRef(iGauss);

    for (auto iNode = 0u; iNode < nNode; iNode++) {
      const auto ni = element->GetNi(iNode,iGauss);

      auto totalAccel = acceleration;
      if (centrifugal) {
        /*--- For nonlinear this should probably use the current (deformed)
         * coordinates, but it should not make a big difference. ---*/
        std::array<su2double, 3> r{}, wr{}, w2r{};
        for (auto iDim = 0u; iDim < nDim; iDim++) {
          r[iDim] = element->GetRefCoord(iNode, iDim) - center[iDim];
        }
        GeometryToolbox::CrossProduct(omega.data(), r.data(), wr.data());
        GeometryToolbox::CrossProduct(omega.data(), wr.data(), w2r.data());
        for (auto iDim = 0; iDim < 3; ++iDim) totalAccel[iDim] -= w2r[iDim];
      }
      std::array<su2double, 3> force{};
      for (auto iDim = 0u; iDim < nDim; iDim++) {
        force[iDim] = weight * ni * jacX * rhoSDL * totalAccel[iDim];
      }
      element->AddFDLA(iNode, force.data());
    }

  }

  /*--- Register the dead load as preaccumulation output. ---*/
  element->SetPreaccOutFDLA();
  AD::EndPreacc();

}


void CFEAElasticity::SetElementProperties(const CElement *element, const CConfig *config) {

  /*--- These variables are set as preaccumulation inputs in Compute_Tangent_Matrix and
  Compute_NodalStress_Term, if you add variables here be sure to register them in those routines too. ---*/
  e   = eI[element->GetIProp()];
  nu  = nuI[element->GetIProp()];
  rhoS = rhoSI[element->GetIProp()];
  rhoSDL = rhoSDLI[element->GetIProp()];
  alpha = alphaI[element->GetIProp()];

  switch (config->GetDVFEA()) {
    case YOUNG_MODULUS:
      e   = dvVal[element->GetIDV()] * e;
      break;
    case POISSON_RATIO:
      nu  = dvVal[element->GetIDV()] * nu;
      break;
    case DENSITY_VAL:
      rhoS = dvVal[element->GetIDV()] * rhoS;
      break;
    case DEAD_WEIGHT:
      rhoSDL = dvVal[element->GetIDV()] * rhoSDL;
      break;
  }

  ComputeLameParameters();

}


void CFEAElasticity::ReadDV(const CConfig *config) {

  int rank = SU2_MPI::GetRank();
  bool masterNode = false;
  SU2_OMP_MASTER
  masterNode = (rank == MASTER_NODE);
  END_SU2_OMP_MASTER

  unsigned long index;

  string filename;
  ifstream propertiesFile;

  /*--- Choose the filename of the design variable ---*/

  string inputName;

  switch (config->GetDVFEA()) {
    case YOUNG_MODULUS:
      inputName = "dv_young.opt";
      break;
    case POISSON_RATIO:
      inputName = "dv_poisson.opt";
      break;
    case DENSITY_VAL:
    case DEAD_WEIGHT:
      inputName = "dv_density.opt";
      break;
    case ELECTRIC_FIELD:
      inputName = "dv_efield.opt";
      break;
    default:
      inputName = "dv.opt";
      break;
  }

  filename = inputName;

  if (masterNode) cout << "Filename: " << filename << "." << endl;

  propertiesFile.open(filename.data(), ios::in);

  /*--- In case there is no file, all elements get the same property (0) ---*/

  if (propertiesFile.fail()) {

    if (masterNode)
      cout << "There is no design variable file." << endl;

    nDV = 1;
    dvVal.reset(new su2double[nDV]);
    for (unsigned short iDV = 0; iDV < nDV; iDV++)
      dvVal[iDV] = 1.0;

  }
  else{

    string textLine;

    /*--- First pass: determine number of design variables ---*/

    unsigned short iDV = 0;

    /*--- Skip the first line: it is the header ---*/

    getline (propertiesFile, textLine);

    while (getline (propertiesFile, textLine)) iDV++;

    /*--- Close the restart file ---*/

    propertiesFile.close();

    nDV = iDV;
    dvVal.reset(new su2double[nDV]);

    /*--- Reopen the file (TODO: improve this) ---*/

    propertiesFile.open(filename.data(), ios::in);

    /*--- Skip the first line: it is the header ---*/

    getline (propertiesFile, textLine);

    iDV = 0;
    while (getline (propertiesFile, textLine)) {

      istringstream pointLine(textLine);

      pointLine >> index >> dvVal[iDV];

      iDV++;

    }

    /*--- Close the restart file ---*/

    propertiesFile.close();

  }

}
