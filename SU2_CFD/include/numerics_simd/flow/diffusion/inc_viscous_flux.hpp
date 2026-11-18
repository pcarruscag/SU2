/*!
 * \file inc_viscous_flux.hpp
 * \brief Decorator class to add the viscous fluxes of incompressible flow.
 * \author P. Gomes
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

#pragma once

#include "../../../numerics/util.hpp"
#include "../../../numerics/CNumerics.hpp"
#include "../../../variables/CTurbSAVariable.hpp"
#include "../variables.hpp"
#include "../sides.hpp"
#include "common.hpp"

/*!
 * \class CIncompressibleViscousFlux
 * \ingroup ViscDiscr
 * \brief Decorator class to add viscous fluxes (incompressible flow), with the UQ perturbation of the
 * Reynolds stresses, QCR, wall functions, the Stochastic Backscatter Model, and the enthalpy diffusion
 * of multicomponent fluids. The Jacobians are w.r.t. the solution variables (pressure, velocity, enthalpy).
 */
template <size_t NDIM, class Double_>
class CIncompressibleViscousFlux {
 public:
  using Double = Double_;
  using Int = typename CLaneTraits<Double>::Int;
  using Scalar = CIncompressibleViscousFlux<NDIM, su2double>;

 protected:
  static constexpr size_t N_DIM = NDIM;
  static constexpr size_t N_PRIM_VAR = N_DIM + 9;
  /*--- Pressure, velocity, and temperature. ---*/
  static constexpr size_t N_PRIM_VAR_GRAD = N_DIM + 2;

  const CConfig& config;
  const bool correct;
  const bool energy;
  const bool useSAQCR;
  const bool wallFun;
  const bool uq;
  const bool uqPermute;
  const size_t uqEigvalComp;
  const su2double uqDeltaB;
  const su2double uqUrlx;
  const bool backscatter;
  const bool stochSolutionVars;
  const su2double stochFdThreshold;
  const bool enthalpyDiffusionFlux;
  const size_t nSpecies;

  const CVariable* turbVars;
  const CVariable* speciesVars;
  const su2activematrix* enthalpyDiffusion;
  const su2activematrix* gradEnthalpyDiffusion;

  /*!
   * \brief Constructor, initialize constants and booleans.
   */
  template <class... Ts>
  CIncompressibleViscousFlux(const CConfig& cfg, int iMesh, const CIncFluxData& data, Ts&...)
      : config(cfg),
        correct(iMesh == MESH_0),
        energy(cfg.GetEnergyEquation()),
        useSAQCR(cfg.GetSAParsedOptions().qcr2000),
        wallFun(cfg.GetWallFunctions()),
        uq(cfg.GetSSTParsedOptions().uq),
        uqPermute(cfg.GetUQPermute()),
        uqEigvalComp(cfg.GetEigValComp()),
        uqDeltaB(cfg.GetUQDeltaB()),
        uqUrlx(cfg.GetUQURLX()),
        backscatter(cfg.GetSBSParam().stochasticBackscatter),
        stochSolutionVars(cfg.GetSBSParam().sbsCtau > 0.0),
        stochFdThreshold(cfg.GetSBSParam().stochFdThreshold),
        enthalpyDiffusionFlux(cfg.GetMulticomponentFluid() && cfg.GetEnergyEquation()),
        nSpecies(cfg.GetnSpecies()),
        turbVars(data.turbVars),
        speciesVars(data.speciesVars),
        enthalpyDiffusion(data.enthalpyDiffusion),
        gradEnthalpyDiffusion(data.gradEnthalpyDiffusion) {
    assert(!(uq || backscatter) || turbVars);
    assert(!enthalpyDiffusionFlux || (speciesVars && enthalpyDiffusion && gradEnthalpyDiffusion));
    assert(nSpecies <= MAX_TRANSPORTED_SPECIES);
  }

  /*!
   * \brief Random contribution of the Stochastic Backscatter Model to the stress tensor.
   */
  template <class PrimVarType, class Sides>
  FORCEINLINE void AddStochReynStress(const Int& iPoint, const Int& jPoint, const Sides& sides, const PrimVarType& avgV,
                                      const CPair<PrimVarType>& v, Matrix<Double, N_DIM, N_DIM>& tau) const {
    static_assert(N_DIM == 3, "The Stochastic Backscatter Model is 3D only.");
    const auto& sa = static_cast<const CTurbSAVariable&>(*turbVars);

    /*--- The stochastic variables are solved for, or the source terms of the Langevin equations are used. ---*/
    Vector<Double, N_DIM> stochVar;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      const Double varI = stochSolutionVars ? GatherVariables(iPoint, sa.GetSolution(), iDim + 1)
                                            : GatherVariables(iPoint, sa.GetLangevinSourceTerms(), iDim);
      const Double varJ = stochSolutionVars
                              ? GatherVariables(jPoint, sides.ContainerJ(sa.GetSolution()), iDim + 1)
                              : GatherVariables(jPoint, sides.ContainerJ(sa.GetLangevinSourceTerms()), iDim);
      stochVar(iDim) = 0.5 * (varI + varJ);
    }
    const Double distI = fmax(GatherVariables(iPoint, sa.GetDESLengthScale()), 1e-10);
    const Double distJ = fmax(GatherVariables(jPoint, sides.ContainerJ(sa.GetDESLengthScale())), 1e-10);
    const Double lesModeI = GatherVariables(iPoint, sa.GetLESMode());
    const Double lesModeJ = GatherVariables(jPoint, sides.ContainerJ(sa.GetLESMode()));
    const su2double intensityCoeff = CNumerics::ComputeStochRelaxFactor(&config);

    /*--- Handle SIMD dimensions 1 by 1. ---*/
    for (size_t k = 0; k < CLaneTraits<Double>::SIZE; ++k) {
      su2double tkeEstimI = 0.0, tkeEstimJ = 0.0;
      if (max(Lane(lesModeI, k), Lane(lesModeJ, k)) > stochFdThreshold) {
        tkeEstimI = pow(Lane(v.i.EddyVisc(), k) / Lane(distI, k), 2);
        tkeEstimJ = pow(Lane(v.j.EddyVisc(), k) / Lane(distJ, k), 2);
      }
      const su2double meanTkeEstim = 0.5 * (tkeEstimI + tkeEstimJ);
      su2double rndVec[N_DIM], stress[3][3];
      for (size_t iDim = 0; iDim < N_DIM; ++iDim) rndVec[iDim] = Lane(stochVar(iDim), k);
      CNumerics::ComputeStochReynStress(Lane(avgV.Density(), k), meanTkeEstim, rndVec, intensityCoeff, stress);
      for (size_t iDim = 0; iDim < N_DIM; ++iDim)
        for (size_t jDim = 0; jDim < N_DIM; ++jDim) Lane(tau(iDim, jDim), k) += stress[iDim][jDim];
    }
  }

  /*!
   * \brief Heat flux due to the enthalpy diffusion of multicomponent fluids, and its derivative w.r.t. the energy
   * variable, from the corrected projected gradients of the species.
   */
  template <class Sides>
  FORCEINLINE void EnthalpyDiffusion(const Int& iPoint, const Int& jPoint, const Sides& sides,
                                     const Vector<Double, N_DIM>& normal, const Vector<Double, N_DIM>& vectorIj,
                                     Double& heatFlux, Double& jacHeatFlux) const {
    const Double projVectorIj = Dot(vectorIj, normal) / fmax(SquaredNorm(vectorIj), EPS);
    heatFlux = 0.0;
    jacHeatFlux = 0.0;
    for (size_t iSpecies = 0; iSpecies < nSpecies; ++iSpecies) {
      const auto gradI = GatherVariables<N_DIM>(iPoint, speciesVars->GetGradient(), iSpecies);
      const auto gradJ = GatherVariables<N_DIM>(jPoint, sides.ContainerJ(speciesVars->GetGradient()), iSpecies);
      const Double varI = GatherVariables(iPoint, speciesVars->GetSolution(), iSpecies);
      const Double varJ = GatherVariables(jPoint, sides.ContainerJ(speciesVars->GetSolution()), iSpecies);
      Double projNormal = 0.0, edgeProj = 0.0;
      for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
        const Double meanGrad = 0.5 * (gradI(iDim) + gradJ(iDim));
        projNormal += meanGrad * normal(iDim);
        edgeProj += meanGrad * vectorIj(iDim);
      }
      const Double projCorrected = projNormal - (edgeProj - (varJ - varI)) * projVectorIj;

      const Double diffI = GatherVariables(iPoint, *enthalpyDiffusion, iSpecies);
      const Double diffJ = GatherVariables(jPoint, sides.ContainerJ(*enthalpyDiffusion), iSpecies);
      heatFlux += 0.5 * (diffI + diffJ) * projCorrected;
      const Double gradDiffI = GatherVariables(iPoint, *gradEnthalpyDiffusion, iSpecies);
      const Double gradDiffJ = GatherVariables(jPoint, sides.ContainerJ(*gradEnthalpyDiffusion), iSpecies);
      jacHeatFlux += 0.5 * (gradDiffI + gradDiffJ) * projCorrected;
    }
  }

  /*!
   * \brief Add viscous contributions to flux and jacobians.
   */
  template <class Sides, class PrimVarType, size_t nVar>
  FORCEINLINE void ViscousTerms(const Int& iEdge, const Int& iPoint, const Int& jPoint, const Sides& sides,
                                const CPair<PrimVarType>& v, const Vector<Double, N_DIM>& vectorIj,
                                const Vector<Double, N_DIM>& normal, const Double& area,
                                const Vector<Double, N_DIM>& unitNormal, const CFlowFluxOptions& opt,
                                Vector<Double, nVar>& flux, Matrix<Double, nVar, nVar>& jacI,
                                Matrix<Double, nVar, nVar>& jacJ) const {
    static_assert(PrimVarType::N_VAR >= N_PRIM_VAR);
    static_assert(nVar == N_DIM + 2);

    if (!opt.viscous) return;

    const auto& solI = NSNodes(sides.NodesI());
    const auto& solJ = NSNodes(sides.NodesJ());

    PrimVarType avgV;
    for (size_t iVar = 0; iVar < PrimVarType::N_VAR; ++iVar) {
      avgV.all(iVar) = 0.5 * (v.i.all(iVar) + v.j.all(iVar));
    }

    /*--- Mean gradient, corrected with the directional derivative (if the points do not coincide). ---*/

    const Double dist2Ij = SquaredNorm(vectorIj);
    const Double zeroDist = dist2Ij == 0.0;

    auto avgGrad = AverageGradient<N_PRIM_VAR_GRAD, N_DIM>(iPoint, solI.GetGradientPrimitive(), jPoint,
                                                           solJ.GetGradientPrimitive());
    if (correct && opt.correctGradient) {
      for (size_t iVar = 0; iVar < N_PRIM_VAR_GRAD; ++iVar) {
        const Double proj = (1 - zeroDist) * (Dot(avgGrad[iVar], vectorIj) - (v.j.all(iVar) - v.i.all(iVar)));
        for (size_t iDim = 0; iDim < N_DIM; ++iDim) avgGrad(iVar, iDim) -= proj * vectorIj(iDim) / (dist2Ij + zeroDist);
      }
    }

    /*--- Stress tensor, laminar if the turbulent part is given by the perturbed Reynolds stresses (UQ). ---*/

    const Double eddyVisc = uq ? Double(0.0) : avgV.EddyVisc();
    auto tau = StressTensor(avgV.LaminarVisc() + eddyVisc, avgGrad);
    if (uq) {
      const Double turbKe = 0.5 * (GatherVariables(iPoint, turbVars->GetSolution()) +
                                   GatherVariables(jPoint, sides.ContainerJ(turbVars->GetSolution())));
      AddPerturbedRSM(avgV, avgGrad, turbKe, tau, uqEigvalComp, uqPermute, uqDeltaB, uqUrlx);
    }
    if constexpr (N_DIM == 3) {
      if (backscatter) AddStochReynStress(iPoint, jPoint, sides, avgV, v, tau);
    }
    if (useSAQCR) {
      const Double totalVisc = avgV.LaminarVisc() + avgV.EddyVisc();
      AddQCR(avgGrad, tau, avgV.EddyVisc() / fmax(totalVisc, EPS));
    }
    if (wallFun) AddTauWall(iPoint, solI.GetTauWall(), jPoint, solJ.GetTauWall(), unitNormal, tau);

    /*--- Projected flux (the stress tensor is not symmetric with the Stochastic Backscatter Model). ---*/

    Vector<Double, nVar> viscFlux;
    viscFlux(0) = 0.0;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      viscFlux(iDim + 1) = 0.0;
      for (size_t jDim = 0; jDim < N_DIM; ++jDim) viscFlux(iDim + 1) += tau(jDim, iDim) * normal(jDim);
    }
    viscFlux(N_DIM + 1) = 0.0;
    Double jacHeatFluxDiff = 0.0;
    if (energy) {
      for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
        viscFlux(N_DIM + 1) += avgV.ThermalCond() * avgGrad(N_DIM + 1, iDim) * normal(iDim);
      }
      if (enthalpyDiffusionFlux) {
        Double heatFluxDiff;
        EnthalpyDiffusion(iPoint, jPoint, sides, normal, vectorIj, heatFluxDiff, jacHeatFluxDiff);
        viscFlux(N_DIM + 1) += heatFluxDiff;
      }
    }
    for (size_t iVar = 0; iVar < nVar; ++iVar) flux(iVar) -= viscFlux(iVar);

    if (!opt.implicit) return;

    /*--- Flux Jacobians (zero if the points coincide), the stress tensor is that of the total viscosity. ---*/

    const Double distIj = sqrt(dist2Ij + zeroDist);
    const Double xi = (1 - zeroDist) * (avgV.LaminarVisc() + avgV.EddyVisc()) / distIj;
    for (size_t iDim = 0; iDim < N_DIM; ++iDim) {
      for (size_t jDim = 0; jDim < N_DIM; ++jDim) {
        const Double dtau = -xi * ((iDim == jDim) + unitNormal(iDim) * unitNormal(jDim) / 3.0);
        jacI(iDim + 1, jDim + 1) -= area * dtau;
        jacJ(iDim + 1, jDim + 1) += area * dtau;
      }
    }
    if (energy) {
      const Double projVectorIj = (1 - zeroDist) * Dot(vectorIj, normal) / (dist2Ij + zeroDist);
      Double dEdh = avgV.ThermalCond() * projVectorIj / avgV.Cp();
      if (enthalpyDiffusionFlux) dEdh += (1 - zeroDist) * jacHeatFluxDiff / avgV.Cp();
      jacI(N_DIM + 1, N_DIM + 1) += dEdh;
      jacJ(N_DIM + 1, N_DIM + 1) -= dEdh;
    }
  }
};
