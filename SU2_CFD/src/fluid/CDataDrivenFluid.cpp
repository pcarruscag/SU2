/*!
 * \file CDataDrivenFluid.cpp
 * \brief Source of the data-driven fluid model class
 * \author E.C.Bunschoten M.Mayer A.Capiello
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

#include "../../include/fluid/CDataDrivenFluid.hpp"
#if defined(HAVE_MLPCPP)
#include "../../../subprojects/MLPCpp/include/CLookUp_ANN.hpp"
#define USE_MLPCPP
#endif

CDataDrivenFluid::CDataDrivenFluid(const CConfig* config, bool display) : CFluidModel() {
  rank = SU2_MPI::GetRank();
  DataDrivenFluidParsedOptions datadrivenFluidOptions = config->GetDataDrivenParsedOptions();

  kindDataDrivenMethod = datadrivenFluidOptions.interpAlgorithmType;

  varnameRho = "Density";
  varnameE = "Energy";

  /*--- Use physics-informed approach ---*/
  useMLPDerivatives = datadrivenFluidOptions.usePINN;

  /*--- Set up interpolation algorithm according to data-driven method. Currently only MLP's are supported. ---*/
  switch (kindDataDrivenMethod) {
    case EnumDatadrivenMethod::MLP:
#ifdef USE_MLPCPP
      lookupMlp =
          new MLPToolbox::CLookUp_ANN(datadrivenFluidOptions.nFilenames, datadrivenFluidOptions.datadrivenFilenames);
      if ((rank == MASTER_NODE) && display) lookupMlp->DisplayNetworkInfo();
#else
      SU2_MPI::Error("SU2 was not compiled with MLPCpp enabled (-Denable-mlpcpp=true).", CURRENT_FUNCTION);
#endif
      break;
    case EnumDatadrivenMethod::LUT:
      if (useMLPDerivatives && (rank == MASTER_NODE) && display)
        cout << "Physics-informed approach currently only works with MLP-based tabulation." << endl;

      lookupTable = new CLookUpTable(datadrivenFluidOptions.datadrivenFilenames[0], varnameRho, varnameE);
      break;
    default:
      break;
  }

  /*--- Relaxation factor and tolerance for Newton solvers. ---*/
  newtonRelaxation = datadrivenFluidOptions.newtonRelaxation;
  newtonTolerance = 1e-10;
  maxIterNewton = 50;

  /*--- Preprocessing of inputs and outputs for the interpolation method. ---*/
  MapInputsToOutputs();

  /*--- Compute approximate ideal gas properties ---*/
  ComputeIdealGasQuantities();
}

CDataDrivenFluid::~CDataDrivenFluid() {
  switch (kindDataDrivenMethod) {
    case EnumDatadrivenMethod::MLP:
#ifdef USE_MLPCPP
      delete lookupMlp;
#endif
      break;
    case EnumDatadrivenMethod::LUT:
      delete lookupTable;
      break;
    default:
      break;
  }
}
void CDataDrivenFluid::MapInputsToOutputs() {
  /*--- Inputs of the data-driven method are density and internal energy. ---*/

  /*--- Required outputs for the interpolation method are entropy and its partial derivatives with respect to energy and
   * density. ---*/
  const string nameEntropy{"s"}, nameDsdrho{"dsdrho_e"}, nameDsde{"dsde"}, nameD2sdrho2{"d2sdrho2"},
      nameD2sdedrho{"d2sdedrho"}, nameD2sde2{"d2sde2"};

  if (kindDataDrivenMethod == EnumDatadrivenMethod::MLP) {
#ifdef USE_MLPCPP
    iomapRhoe = MLPToolbox::CIOMap();
    iomapRhoe.AddQueryInput(varnameRho, &rhoQuery);
    iomapRhoe.AddQueryInput(varnameE, &eQuery);
    iomapRhoe.AddQueryOutput(nameEntropy, &entropy);

    if (useMLPDerivatives) {
      iomapRhoe.AddQueryJacobian(nameEntropy, varnameRho, &dsdrhoE);
      iomapRhoe.AddQueryJacobian(nameEntropy, varnameE, &dsdeRho);
      iomapRhoe.AddQueryHessian(nameEntropy, varnameRho, varnameRho, &d2sdrho2);
      iomapRhoe.AddQueryHessian(nameEntropy, varnameE, varnameRho, &d2sdedrho);
      iomapRhoe.AddQueryHessian(nameEntropy, varnameE, varnameE, &d2sde2);
    } else {
      iomapRhoe.AddQueryOutput(nameDsdrho, &dsdrhoE);
      iomapRhoe.AddQueryOutput(nameDsde, &dsdeRho);
      iomapRhoe.AddQueryOutput(nameD2sdrho2, &d2sdrho2);
      iomapRhoe.AddQueryOutput(nameD2sde2, &d2sde2);
      iomapRhoe.AddQueryOutput(nameD2sdedrho, &d2sdedrho);
    }

    lookupMlp->PairVariableswithMLPs(iomapRhoe);
#endif
  } else {
    lutIdxS = lookupTable->GetIndexOfVar(nameEntropy);
    lutIdxDsdrhoE = lookupTable->GetIndexOfVar(nameDsdrho);
    lutIdxDsdeRho = lookupTable->GetIndexOfVar(nameDsde);
    lutIdxD2sde2 = lookupTable->GetIndexOfVar(nameD2sde2);
    lutIdxD2sdedrho = lookupTable->GetIndexOfVar(nameD2sdedrho);
    lutIdxD2sdrho2 = lookupTable->GetIndexOfVar(nameD2sdrho2);

    lutLookupIndices.push_back(lutIdxS);
    outputsRhoe.push_back(&entropy);
    lutLookupIndices.push_back(lutIdxDsdeRho);
    outputsRhoe.push_back(&dsdeRho);
    lutLookupIndices.push_back(lutIdxDsdrhoE);
    outputsRhoe.push_back(&dsdrhoE);
    lutLookupIndices.push_back(lutIdxD2sde2);
    outputsRhoe.push_back(&d2sde2);
    lutLookupIndices.push_back(lutIdxD2sdedrho);
    outputsRhoe.push_back(&d2sdedrho);
    lutLookupIndices.push_back(lutIdxD2sdrho2);
    outputsRhoe.push_back(&d2sdrho2);
  }
}

void CDataDrivenFluid::SetTDStateRhoe(su2double rho, su2double e) {
  density = max(min(rho, rhoMax), rhoMin);
  staticEnergy = max(min(e, eMax), eMin);

  AD::StartPreacc();
  AD::SetPreaccIn(density);
  AD::SetPreaccIn(staticEnergy);

  /*--- Compute thermodynamic state based on density and energy. ---*/

  density = max(min(rho, rhoMax), rhoMin);
  staticEnergy = max(min(e, eMax), eMin);

  EvaluateDataset(density, staticEnergy);

  const su2double rho2 = density * density;
  /*--- Compute primary flow variables. ---*/
  temperature = pow(dsdeRho, -1);
  pressure = -rho2 * temperature * dsdrhoE;
  enthalpy = staticEnergy + pressure / density;

  /*--- Compute secondary flow variables ---*/
  dTdeRho = -temperature * temperature * d2sde2;
  dTdrhoE = -temperature * temperature * d2sdedrho;

  /*--- Compute speed of sound. ---*/
  dPdeRho = -rho2 * temperature * (-temperature * (d2sde2 * dsdrhoE) + d2sdedrho);
  dPdrhoE = -density * temperature * (dsdrhoE * (2 - density * temperature * d2sdedrho) + density * d2sdrho2);

  soundSpeed2 = dPdrhoE - (dsdrhoE / dsdeRho) * dPdeRho;

  /*--- Compute enthalpy and entropy derivatives required for Giles boundary conditions. ---*/
  dhdrhoE = -pressure * (1 / rho2) + dPdrhoE / density;
  dhdeRho = 1 + dPdeRho / density;

  /*--- Compute specific heat at constant volume and specific heat at constant pressure. ---*/
  cv = 1 / dTdeRho;
  dhdrhoP = dhdrhoE - dhdeRho * (1 / dPdeRho) * dPdrhoE;
  dhdPRho = dhdeRho * (1 / dPdeRho);
  dsdrhoP = dsdrhoE - dPdrhoE * (1 / dPdeRho) * dsdeRho;
  dsdPRho = dsdeRho / dPdeRho;

  const su2double drhodeP = -dPdeRho / dPdrhoE;
  const su2double dTdeP = dTdeRho + dTdrhoE * drhodeP;
  const su2double dhdeP = dhdeRho + drhodeP * dhdrhoE;
  cp = dhdeP / dTdeP;

  AD::SetPreaccOut(temperature);
  AD::SetPreaccOut(soundSpeed2);
  AD::SetPreaccOut(dPdeRho);
  AD::SetPreaccOut(dPdrhoE);
  AD::SetPreaccOut(dTdeRho);
  AD::SetPreaccOut(dTdrhoE);
  AD::SetPreaccOut(pressure);
  AD::SetPreaccOut(entropy);
  AD::SetPreaccOut(cp);
  AD::SetPreaccOut(cv);
  AD::EndPreacc();
}

void CDataDrivenFluid::SetTDStatePT(su2double p, su2double t) {
  /*--- Find nearest neighbor on pressure-temperature thermodynamic table ---*/
  const auto iNearest = coarseTDTable.FindNode(iP, p, iT, t);
  eStart = valsETable[iNearest];
  rhoStart = valsRhoTable[iNearest];

  /*--- Run 2D Newton solver for pressure and temperature ---*/
  RunNewtonSolver(p, t, pressure, temperature, dPdrhoE, dPdeRho, dTdrhoE, dTdeRho);
}

void CDataDrivenFluid::SetTDStatePrho(su2double p, su2double rho) {
  /*--- Computing static energy according to pressure and density. ---*/
  SetEnergyPrho(p, rho);
}

void CDataDrivenFluid::SetEnergyPrho(su2double p, su2double rho) {
  /*--- Find nearest neighbor on pressure-density thermodynamic table ---*/
  const auto iNearest = coarseTDTable.FindNode(iP, p, iRho, rho);
  staticEnergy = valsETable[iNearest];
  density = rho;

  /*--- Run 1D Newton solver for pressure at constant density. ---*/
  RunNewtonSolver(p, pressure, staticEnergy, dPdeRho);
}

void CDataDrivenFluid::SetTDStateRhoT(su2double rho, su2double t) {
  /*--- Find nearest neighbor on density-temperature thermodynamic table ---*/
  const auto iNearest = coarseTDTable.FindNode(iRho, rho, iT, t);
  staticEnergy = valsETable[iNearest];
  density = rho;

  /*--- Run 1D Newton solver for temperature at constant density. ---*/
  RunNewtonSolver(t, temperature, staticEnergy, dTdeRho);
}

void CDataDrivenFluid::SetTDStateHs(su2double h, su2double s) {
  /*--- Initial values for density and static energy from previous thermodynamic call. ---*/
  eStart = staticEnergy;
  rhoStart = density;
  /*--- Run 2D Newton solver for enthalpy and entropy. ---*/
  RunNewtonSolver(h, s, enthalpy, entropy, dhdrhoE, dhdeRho, dsdrhoE, dsdeRho);
}

void CDataDrivenFluid::SetTDStatePs(su2double p, su2double s) {
  /*--- Initial values for density and static energy from previous thermodynamic call. ---*/
  eStart = staticEnergy;
  rhoStart = density;
  /*--- Run 2D Newton solver for pressure and entropy ---*/
  RunNewtonSolver(p, s, pressure, entropy, dPdrhoE, dPdeRho, dsdrhoE, dsdeRho);
}

void CDataDrivenFluid::ComputeDerivativeNRBCPrho(su2double p, su2double rho) {
  SetTDStatePrho(p, rho);

  dhdrhoP = dhdrhoE - dhdeRho * (1 / dPdeRho) * dPdrhoE;
  dhdPRho = dhdeRho * (1 / dPdeRho);
  dsdrhoP = dsdrhoE - dPdrhoE * (1 / dPdeRho) * dsdeRho;
  dsdPRho = dsdeRho / dPdeRho;
}

unsigned long CDataDrivenFluid::PredictMLP(su2double rho, su2double e) {
  unsigned long exitCode = 0;
/*--- Evaluate MLP collection for the given values for density and energy. ---*/
#ifdef USE_MLPCPP
  rhoQuery = rho;
  eQuery = e;
  if (!lookupMlp->Predict(iomapRhoe)) exitCode = 1;
#endif

  return exitCode;
}

unsigned long CDataDrivenFluid::PredictLUT(su2double rho, su2double e) {
  bool inside = lookupTable->LookUpXY(lutLookupIndices, outputsRhoe, rho, e);
  if (inside) return 0;
  return 1;
}

void CDataDrivenFluid::EvaluateDataset(su2double rho, su2double e) {
  /*--- Evaluate dataset based on regression method. ---*/
  switch (kindDataDrivenMethod) {
    case EnumDatadrivenMethod::LUT:
      outsideDataset = PredictLUT(rho, e);
      break;
    case EnumDatadrivenMethod::MLP:
      outsideDataset = PredictMLP(rho, e);
      break;
    default:
      break;
  }
}

void CDataDrivenFluid::RunNewtonSolver(const su2double y1Target, const su2double y2Target, const su2double& y1,
                                       const su2double& y2, const su2double& dY1drho, const su2double& dY1de,
                                       const su2double& dY2drho, const su2double& dY2de) {
  /*--- 2D Newton solver, computing the density and internal energy values corresponding to y1Target and y2Target.
   * ---*/

  AD::StartPreacc();
  AD::SetPreaccIn(y1Target);
  AD::SetPreaccIn(y2Target);
  /*--- Setting initial values for density and energy. ---*/
  su2double rho = rhoStart, e = eStart;

  bool converged = false;
  unsigned long iter = 0;
  su2double extraRelaxation{1.0};
  /*--- Initiating Newton solver ---*/
  while (!converged && (iter < maxIterNewton)) {
    /*--- Determine thermodynamic state based on current density and energy. ---*/
    SetTDStateRhoe(rho, e);

    /*--- Determine residuals. ---*/
    const su2double deltaY1 = y1 - y1Target;
    const su2double deltaY2 = y2 - y2Target;

    /*--- Continue iterative process if residuals are outside tolerances. ---*/
    if ((abs(deltaY1 / y1) < newtonTolerance) && (abs(deltaY2 / y2) < newtonTolerance)) {
      converged = true;
    } else {
      /*--- Compute step size for density and energy. ---*/
      const su2double determinant = (dY1drho) * (dY2de) - (dY1de) * (dY2drho);
      const su2double deltaRho = (dY2de * deltaY1 - dY1de * deltaY2) / determinant;
      const su2double deltaE = (-dY2drho * deltaY1 + dY1drho * deltaY2) / determinant;

      extraRelaxation = 1.0;
      /*--- Check if updated values exceed the bounds. If so, apply extra relaxation. ---*/
      if (rho - deltaRho <= rhoMin)
        extraRelaxation = min(extraRelaxation, 0.5 * (rho - rhoMin) / (newtonRelaxation * deltaRho));
      if (rho - deltaRho >= rhoMax)
        extraRelaxation = min(extraRelaxation, 0.5 * (rho - rhoMax) / (newtonRelaxation * deltaRho));

      if (e - deltaE <= eMin) extraRelaxation = min(extraRelaxation, 0.5 * (e - eMin) / (newtonRelaxation * deltaE));
      if (e - deltaE >= eMax) extraRelaxation = min(extraRelaxation, 0.5 * (e - eMax) / (newtonRelaxation * deltaE));

      /*--- Update density and energy values. ---*/
      rho -= extraRelaxation * newtonRelaxation * deltaRho;
      e -= extraRelaxation * newtonRelaxation * deltaE;
    }
    iter++;
  }
  nIterNewton = iter;
  AD::SetPreaccOut(density);
  AD::SetPreaccOut(staticEnergy);
  AD::EndPreacc();
  /*--- Evaluation of final state. ---*/
  SetTDStateRhoe(density, staticEnergy);
}

void CDataDrivenFluid::RunNewtonSolver(const su2double yTarget, const su2double& y, su2double& x,
                                       const su2double& dYdX) {
  /*--- 1D Newton solver, computing the density or internal energy value corresponding to yTarget. ---*/

  bool converged = false;
  unsigned long iter = 0;

  AD::StartPreacc();
  AD::SetPreaccIn(yTarget);
  AD::SetPreaccIn(x);
  /*--- Initiating Newton solver. ---*/
  while (!converged && (iter < maxIterNewton)) {
    /*--- Determine thermodynamic state based on current density and energy. ---*/
    SetTDStateRhoe(density, staticEnergy);

    /*--- Determine residual ---*/
    const su2double deltaY = yTarget - y;

    /*--- Continue iterative process if residuals are outside tolerances. ---*/
    if (abs(deltaY / y) < newtonTolerance) {
      converged = true;
    } else {
      const su2double deltaX = deltaY / dYdX;

      /*--- Update energy value ---*/
      x += newtonRelaxation * deltaX;
    }
    iter++;
  }
  AD::SetPreaccOut(density);
  AD::SetPreaccOut(staticEnergy);
  AD::EndPreacc();

  /*--- Calculate thermodynamic state based on converged values for density and energy. ---*/
  SetTDStateRhoe(density, staticEnergy);

  nIterNewton = iter;
}

void CDataDrivenFluid::ComputeIdealGasQuantities() {
  /*--- Obtain minimum and maximum density and static energy from data set. ---*/
  switch (kindDataDrivenMethod) {
    case EnumDatadrivenMethod::LUT:
      rhoMin = *lookupTable->GetTableLimitsX().first;
      eMin = *lookupTable->GetTableLimitsY().first;
      rhoMax = *lookupTable->GetTableLimitsX().second;
      eMax = *lookupTable->GetTableLimitsY().second;
      break;
    case EnumDatadrivenMethod::MLP:
#ifdef USE_MLPCPP
      rhoMin = iomapRhoe.GetInputNorm(varnameRho).first;
      eMin = iomapRhoe.GetInputNorm(varnameE).first;
      rhoMax = iomapRhoe.GetInputNorm(varnameRho).second;
      eMax = iomapRhoe.GetInputNorm(varnameE).second;
#endif
      break;
    default:
      break;
  }
  /*--- Create a five-by-five thermodynamic table used to provide initial guess for Newton solver ---*/
  coarseTDTable = MiniTable2D();
  const size_t nTableCoarse{5}, nPTable = nTableCoarse * nTableCoarse;
  /*--- Variables included in table: density, static energy, pressure, temperature ---*/
  coarseTDTable.SetNVars(4);
  coarseTDTable.SetNPoints(nPTable);
  coarseTDTable.SizeTable();
  /*--- Discretize thermodynamic space in terms of density and static energy ---*/
  valsRhoTable.resize(nPTable);
  valsETable.resize(nPTable);
  const su2double deltaRho = (rhoMax - rhoMin) / (nTableCoarse - 1);
  const su2double deltaE = (eMax - eMin) / (nTableCoarse - 1);
  /*--- Calculate thermodynamic states on the table nodes ---*/
  size_t kNode = 0;
  for (auto iNode = 0u; iNode < nTableCoarse; iNode++) {
    for (auto jNode = 0u; jNode < nTableCoarse; jNode++) {
      valsRhoTable[kNode] = rhoMin + deltaRho * iNode;
      valsETable[kNode] = eMin + deltaE * jNode;
      SetTDStateRhoe(valsRhoTable[kNode], valsETable[kNode]);
      coarseTDTable.SetTableData(iRho, kNode, valsRhoTable[kNode]);
      coarseTDTable.SetTableData(iE, kNode, valsETable[kNode]);
      coarseTDTable.SetTableData(iP, kNode, pressure);
      coarseTDTable.SetTableData(iT, kNode, temperature);
      kNode++;
    }
  }
  coarseTDTable.ScaleTableData();
}

void MiniTable2D::SizeTable() { tdData.resize(nVars, nP); }

void MiniTable2D::ScaleTableData() {
  tdDataMax.resize(nVars);
  tdDataMin.resize(nVars);
  for (auto iVar = 0u; iVar < nVars; iVar++) {
    tdDataMin[iVar] = *min_element(tdData[iVar], tdData[iVar] + nP);
    tdDataMax[iVar] = *max_element(tdData[iVar], tdData[iVar] + nP);
    for (auto iX = 0u; iX < nP; iX++)
      tdData[iVar][iX] = (tdData[iVar][iX] - tdDataMin[iVar]) / (tdDataMax[iVar] - tdDataMin[iVar]);
  }
}

size_t MiniTable2D::FindNode(const size_t iX, const su2double x, const size_t iY, const su2double y) const {
  const su2double valXNorm = (x - tdDataMin[iX]) / (tdDataMax[iX] - tdDataMin[iX]),
                  valYNorm = (y - tdDataMin[iY]) / (tdDataMax[iY] - tdDataMin[iY]);
  const auto valsTableX = tdData[iX], valsTableY = tdData[iY];
  size_t iMin{0};
  su2double distMax{1e3};
  for (size_t iQ = 0; iQ < nP; iQ++) {
    su2double dist = pow(valXNorm - valsTableX[iQ], 2) + pow(valYNorm - valsTableY[iQ], 2);
    if (dist < distMax) {
      iMin = iQ;
      distMax = dist;
    }
  }
  return iMin;
}
