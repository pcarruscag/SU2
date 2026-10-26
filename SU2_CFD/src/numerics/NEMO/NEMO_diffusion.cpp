/*!
 * \file NEMO_diffusion.cpp
 * \brief Implementation of numerics classes for discretization
 *        of viscous fluxes in fluid flow NEMO problems.
 * \author S.R. Copeland, W. Maier, C. Garbacz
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

#include "../../../include/numerics/NEMO/NEMO_diffusion.hpp"
#include "../../../../Common/include/toolboxes/geometry_toolbox.hpp"

CAvgGradNEMO::CAvgGradNEMO(unsigned short valNDim,
                             unsigned short valNVar,
                             unsigned short valNPrimVar,
                             unsigned short valNPrimVarGrad,
                             CConfig *config) : CNEMONumerics(valNDim, valNVar,
                                                              valNPrimVar, valNPrimVarGrad,
                                                              config) {

  /*--- Compressible flow, primitive variables ---*/
  primVarI    = new su2double [nPrimVar];
  primVarJ    = new su2double [nPrimVar];
  meanPrimVar = new su2double [nPrimVar];

  meanU      = new su2double[nVar];
  meanDPdU   = new su2double[nVar];
  meanDTdU   = new su2double[nVar];
  meanDTvedU = new su2double[nVar];
  meanEve    = new su2double[nSpecies];
  meanCvve   = new su2double[nSpecies];
  meanGU     = new su2double*[nVar];
  for (auto iVar = 0ul; iVar < nVar; iVar++)
    meanGU[iVar] = new su2double[nDim];

  meanDiffusionCoeff = new su2double[nSpecies];

  /*--- Compressible flow, primitive gradient variables ---*/
  meanGradPrimVar = new su2double* [nPrimVarGrad];
  for (auto iVar = 0ul; iVar < nPrimVarGrad; iVar++)
    meanGradPrimVar[iVar] = new su2double [nDim];

  flux   = new su2double[nVar];
  jacobianI = new su2double* [nVar];
  jacobianJ = new su2double* [nVar];
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    jacobianI[iVar] = new su2double [nVar];
    jacobianJ[iVar] = new su2double [nVar];
  }

}

CAvgGradNEMO::~CAvgGradNEMO() {

  delete [] primVarI;
  delete [] primVarJ;
  delete [] meanPrimVar;
  delete [] meanDiffusionCoeff;

  delete [] meanU;
  delete [] meanDPdU;
  delete [] meanDTdU;
  delete [] meanDTvedU;
  delete [] meanEve;
  delete [] meanCvve;
  for (auto iVar = 0ul; iVar < nVar; iVar++)
    delete [] meanGU[iVar];
  delete [] meanGU;

  for (auto iVar = 0ul; iVar < nPrimVarGrad; iVar++)
    delete [] meanGradPrimVar[iVar];
  delete [] meanGradPrimVar;
  delete [] flux;

  if (jacobianI != nullptr) {
    for (auto iVar = 0ul; iVar < nVar; iVar++) {
      delete [] jacobianI[iVar];
      delete [] jacobianJ[iVar];
    }
    delete [] jacobianI;
    delete [] jacobianJ;
  }

}

CNumerics::ResidualType<> CAvgGradNEMO::ComputeResidual(const CConfig *config) {

  /*--- Normalized normal vector ---*/
  area = GeometryToolbox::Norm(nDim, normal);

  for (auto iDim = 0ul; iDim < nDim; iDim++)
    unitNormal[iDim] = normal[iDim]/area;

  /*--- Mean transport coefficients ---*/
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
    meanDiffusionCoeff[iSpecies] = 0.5*(diffusionCoeffI[iSpecies] +
                                          diffusionCoeffJ[iSpecies]);
  meanLaminarViscosity           = 0.5*(laminarViscosityI +
                                          laminarViscosityJ);
  meanEddyViscosity              = 0.5*(eddyViscosityI +
                                          eddyViscosityJ);
  meanThermalConductivity        = 0.5*(thermalConductivityI +
                                          thermalConductivityJ);
  meanThermalConductivityVe     = 0.5*(thermalConductivityVeI +
                                          thermalConductivityVeJ);

  /*--- Mean gradient approximation ---*/
  // Mass fraction
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
    primVarI[iSpecies] = vI[iSpecies]/vI[rhoIndex];
    primVarJ[iSpecies] = vJ[iSpecies]/vJ[rhoIndex];
    meanPrimVar[iSpecies] = 0.5*(primVarI[iSpecies] + primVarJ[iSpecies]);
    for (auto iDim = 0ul; iDim < nDim; iDim++) {
      meanGradPrimVar[iSpecies][iDim] = 0.5*(1.0/vI[rhoIndex] * (primVarGradI[iSpecies][iDim] -
                                              primVarI[iSpecies] * primVarGradI[rhoIndex][iDim]) +
                                              1.0/vJ[rhoIndex] * (primVarGradJ[iSpecies][iDim] -
                                              primVarJ[iSpecies] * primVarGradJ[rhoIndex][iDim]));
    }
  }

  for (auto iVar = nSpecies; iVar < nPrimVar; iVar++) {
    primVarI[iVar] = vI[iVar];
    primVarJ[iVar] = vJ[iVar];
    meanPrimVar[iVar] = 0.5*(primVarI[iVar]+primVarJ[iVar]);
  }
  for (auto iVar = nSpecies; iVar < nPrimVarGrad; iVar++) {
    for (auto iDim = 0; iDim < nDim; iDim++) {
      meanGradPrimVar[iVar][iDim] = 0.5*(primVarGradI[iVar][iDim] +
                                          primVarGradJ[iVar][iDim]);
    }
  }
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
    meanEve[iSpecies]  = 0.5*(eveI[iSpecies]  + eveJ[iSpecies]);
    meanCvve[iSpecies] = 0.5*(cvveI[iSpecies] + cvveJ[iSpecies]);
  }

  /*--- Get projected flux tensor ---*/
  GetViscousProjFlux(meanPrimVar, meanGradPrimVar, meanEve, normal,
                     meanDiffusionCoeff, meanLaminarViscosity, meanEddyViscosity,
                     meanThermalConductivity, meanThermalConductivityVe,
                     config);


  /*--- Update viscous residual ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++)
    flux[iVar] = projFluxTensor[iVar];

  /*--- Compute the implicit part ---*/
  if (implicit) {

  su2double distIj2[MAXNDIM] = {0.0};
  GeometryToolbox::Distance(nDim, coordJ, coordI, distIj2);
  distIj = GeometryToolbox::Norm(nDim, distIj2);

    for (auto iVar = 0ul; iVar < nVar; iVar++) {
      for (auto jVar = 0ul; jVar < nVar; jVar++) {
        jacobianI[iVar][jVar] = 0.0;
        jacobianJ[iVar][jVar] = 0.0;
      }
    }
    GetViscousProjJacs(meanPrimVar, meanEve, meanCvve,
                       meanDiffusionCoeff, meanLaminarViscosity,meanEddyViscosity,
                       meanThermalConductivity, meanThermalConductivityVe,
                       distIj, unitNormal, area, projFluxTensor,
                       jacobianI, jacobianJ, config);
  }

  return ResidualType<>(flux, jacobianI, jacobianJ);

}

CAvgGradCorrectedNEMO::CAvgGradCorrectedNEMO(unsigned short valNDim,
                                               unsigned short valNVar,
                                               unsigned short valNPrimVar,
                                               unsigned short valNPrimVarGrad,
                                               CConfig *config) : CNEMONumerics(valNDim, valNVar, valNPrimVar, valNPrimVarGrad,
                                                          config) {

  implicit = (config->GetKindTimeIntSchemeFlow() == EULER_IMPLICIT);

  /*--- Rename for convenience ---*/
  nDim         = valNDim;
  nVar         = valNVar;
  nPrimVar     = valNPrimVar;
  nPrimVarGrad = valNPrimVarGrad;

  /*--- Compressible flow, primitive variables ---*/
  primVarI    = new su2double [nPrimVar];
  primVarJ    = new su2double [nPrimVar];
  meanPrimVar = new su2double [nPrimVar];

  meanEve  = new su2double[nSpecies];
  meanCvve = new su2double[nSpecies];

  meanDiffusionCoeff = new su2double[nSpecies];

  /*--- Compressible flow, primitive gradient variables ---*/
  meanGradPrimVar = new su2double* [nPrimVarGrad];
  for (auto iVar = 0ul; iVar < nPrimVarGrad; iVar++)
    meanGradPrimVar[iVar] = new su2double [nDim];


  flux   = new su2double[nVar];
  jacobianI = new su2double* [nVar];
  jacobianJ = new su2double* [nVar];
  for (auto iVar = 0ul; iVar < nVar; iVar++) {
    jacobianI[iVar] = new su2double [nVar];
    jacobianJ[iVar] = new su2double [nVar];
  }

}

CAvgGradCorrectedNEMO::~CAvgGradCorrectedNEMO() {

  delete [] primVarI;
  delete [] primVarJ;
  delete [] meanPrimVar;

  delete [] meanEve;
  delete [] meanCvve;

  delete [] meanDiffusionCoeff;

  for (auto iVar = 0ul; iVar < nPrimVarGrad; iVar++)
    delete [] meanGradPrimVar[iVar];
  delete [] meanGradPrimVar;


  delete [] flux;

  if (jacobianI != nullptr) {
    for (auto iVar = 0ul; iVar < nVar; iVar++) {
      delete [] jacobianI[iVar];
      delete [] jacobianJ[iVar];
    }
  delete [] jacobianI;
  delete [] jacobianJ;
  }

}

CNumerics::ResidualType<> CAvgGradCorrectedNEMO::ComputeResidual(const CConfig *config) {

  /*--- Normalized normal vector ---*/
  area = GeometryToolbox::Norm(nDim, normal);

  for (auto iDim = 0ul; iDim < nDim; iDim++)
    unitNormal[iDim] = normal[iDim]/area;

  /*--- Compute vector going from iPoint to jPoint ---*/
  for (auto iDim = 0ul; iDim < nDim; iDim++) {
    edgeVector[iDim] = coordJ[iDim]-coordI[iDim];
  }
  const su2double distIj2 = GeometryToolbox::SquaredNorm(nDim, edgeVector);

  /*--- Make a local copy of the primitive variables ---*/
  // NOTE: We are transforming the species density terms to species mass fractions
  // Mass fraction
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
    primVarI[iSpecies] = vI[iSpecies]/vI[rhoIndex];
    primVarJ[iSpecies] = vJ[iSpecies]/vJ[rhoIndex];
    meanPrimVar[iSpecies] = 0.5*(primVarI[iSpecies] + primVarJ[iSpecies]);
    for (auto iDim = 0ul; iDim < nDim; iDim++) {
      meanGradPrimVar[iSpecies][iDim] = 0.5*(1.0/vI[rhoIndex] *
                                              (primVarGradI[iSpecies][iDim] -
                                               primVarI[iSpecies] *
                                               primVarGradI[rhoIndex][iDim]) +
                                              1.0/vJ[rhoIndex] *
                                              (primVarGradJ[iSpecies][iDim] -
                                               primVarJ[iSpecies] *
                                               primVarGradJ[rhoIndex][iDim]));
    }
  }
  for (auto iVar = nSpecies; iVar < nPrimVar; iVar++) {
    primVarI[iVar] = vI[iVar];
    primVarJ[iVar] = vJ[iVar];
    meanPrimVar[iVar] = 0.5*(primVarI[iVar]+primVarJ[iVar]);
  }
  for (auto iVar = nSpecies; iVar < nPrimVarGrad; iVar++) {
    for (auto iDim = 0ul; iDim < nDim; iDim++) {
      meanGradPrimVar[iVar][iDim] = 0.5*(primVarGradI[iVar][iDim] +
                                          primVarGradJ[iVar][iDim]);
    }
  }
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++) {
    meanEve[iSpecies]  = 0.5*(eveI[iSpecies]  + eveJ[iSpecies]);
    meanCvve[iSpecies] = 0.5*(cvveI[iSpecies] + cvveJ[iSpecies]);
  }

  /*--- Mean transport coefficients ---*/
  for (auto iSpecies = 0ul; iSpecies < nSpecies; iSpecies++)
    meanDiffusionCoeff[iSpecies] = 0.5*(diffusionCoeffI[iSpecies] +
                                          diffusionCoeffJ[iSpecies]);
  meanLaminarViscosity           = 0.5*(laminarViscosityI +
                                          laminarViscosityJ);
  meanEddyViscosity              = 0.5*(eddyViscosityI +
                                          eddyViscosityJ);
  meanThermalConductivity        = 0.5*(thermalConductivityI +
                                          thermalConductivityJ);
  meanThermalConductivityVe     = 0.5*(thermalConductivityVeI +
                                          thermalConductivityVeJ);

  /*--- Projection of the mean gradient in the direction of the edge ---*/
  for (auto iVar = 0ul; iVar < nPrimVarGrad; iVar++) {
    su2double projMeanGradPrimVarEdge = GeometryToolbox::DotProduct(nDim, meanGradPrimVar[iVar], edgeVector);
    for (auto iDim = 0ul; iDim < nDim; iDim++) {
      meanGradPrimVar[iVar][iDim] -= (projMeanGradPrimVarEdge -
                                       (primVarJ[iVar]-primVarI[iVar]))*edgeVector[iDim] / distIj2;
    }
  }

  /*--- Get projected flux tensor ---*/
  GetViscousProjFlux(meanPrimVar, meanGradPrimVar, meanEve,
                     normal, meanDiffusionCoeff,
                     meanLaminarViscosity,
                     meanEddyViscosity,
                     meanThermalConductivity,
                     meanThermalConductivityVe,
                     config);

  /*--- Update viscous residual ---*/
  for (auto iVar = 0ul; iVar < nVar; iVar++)
    flux[iVar] = projFluxTensor[iVar];

  /*--- Compute the implicit part ---*/
  if (implicit) {
    distIj = sqrt(distIj2);

    for (auto iVar = 0ul; iVar < nVar; iVar++) {
      for (unsigned short jVar = 0; jVar < nVar; jVar++) {
        jacobianI[iVar][jVar] = 0.0;
        jacobianJ[iVar][jVar] = 0.0;
      }
    }
    GetViscousProjJacs(meanPrimVar, meanEve, meanCvve,
                       meanDiffusionCoeff, meanLaminarViscosity, meanEddyViscosity,
                       meanThermalConductivity, meanThermalConductivityVe,
                       distIj, unitNormal, area, projFluxTensor,
                       jacobianI, jacobianJ, config);

  }

  return ResidualType<>(flux, jacobianI, jacobianJ);

}
