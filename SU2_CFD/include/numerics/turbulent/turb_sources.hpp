/*!
 * \file turb_sources.hpp
 * \brief Numerics classes for integration of source terms in turbulence problems.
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

#include "../../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../scalar/scalar_sources.hpp"

/*!
 * \class CSAVariables
 * \ingroup SourceDiscr
 * \brief Structure with SA common auxiliary functions and constants.
 */
struct CSAVariables {
  /*--- List of constants ---*/
  const su2double cv13 = pow(7.1, 3);
  const su2double k2 = pow(0.41, 2);
  const su2double cb1 = 0.1355;
  const su2double cw2 = 0.3;
  const su2double ct3 = 1.2;
  const su2double ct4 = 0.5;
  const su2double cw36 = pow(2, 6);
  const su2double sigma = 2.0 / 3.0;
  const su2double cb2 = 0.622;
  const su2double cb2Sigma = cb2 / sigma;
  const su2double cw1 = cb1 / k2 + (1 + cb2) / sigma;
  const su2double cr1 = 0.5;
  const su2double cRot = 2.0;
  const su2double c2 = 0.7, c3 = 0.9;

  /*--- List of auxiliary functions ---*/
  su2double ft2, dFt2, r, dR, g, dG, glim, fw, dFw, ji, dJi, shat, dShat, fv1, dFv1, fv2, dFv2, prod;

  /*--- List of helpers ---*/
  su2double omega, distI2, invK2D2, invShat, g6, norm2Grad;

  su2double intermittency, interDestrFactor;
};

/*!
 * \class CSourceBase_TurbSA
 * \ingroup SourceDiscr
 * \brief Class for integrating the source terms of the Spalart-Allmaras turbulence model equation.
 * The variables that are subject to change in each variation/correction have their own class.
 * \note Additional source terms (e.g. compressibility) are implemented as decorators.
 */
template <class FlowIndices, class Omega, class ft2, class ModVort, class rFunc, class SourceTerms>
class CSourceBaseTurbSA : public CNumerics {
 protected:
  /*--- Residual and Jacobian ---*/
  su2double residual[4], *jacobianI[4]; /*!< \brief Increase the size of residual and Jacobian for Langevin equations
                                           (Stochastic Backscatter Model).*/
  su2double
      jacobianBuffer[16]; /*!< \brief Static storage for the Jacobian (which needs to be pointer for return type). */

  const FlowIndices idx;         /*!< \brief Object to manage the access to the flow primitives. */
  const SAParsedOptions options; /*!< \brief Struct with SA options. */
  const bool axisymmetric = false;

  bool transitionLM;

  /*!
   * \brief Add contribution from diffusion due to axisymmetric formulation to 2D residual
   */
  inline void ResidualAxisymmetricDiffusion(su2double sigma) {
    if (coordI[1] < EPS) return;

    const su2double yinv = 1.0 / coordI[1];
    const su2double& nue = scalarVarI[0];

    const auto& density = vI[idx.Density()];
    const auto& laminarViscosity = vI[idx.LaminarViscosity()];

    const su2double nu = laminarViscosity / density;

    su2double nuE;

    if (options.version == SaOptions::NEG && nue < 0.0) {
      const su2double cn1 = 16.0;
      const su2double xi = nue / nu;
      const su2double fn = (cn1 + xi * xi * xi) / (cn1 - xi * xi * xi);
      nuE = nu + fn * nue;
    } else {
      nuE = nu + nue;
    }

    /* Diffusion source term */
    const su2double dvAxi = (1.0 / sigma) * nuE * scalarVarGradI[0][1];

    residual[0] += yinv * dvAxi * volume;
  }

  /*!
   * \brief Include source-term residuals for Langevin equations (Stochastic Backscatter Model)
   */
  inline void ResidualStochEquations(su2double valTimeStep, const su2double ct, su2double lengthScale,
                                     su2double desConst, const CSAVariables& var, TimeMarching timeMarching,
                                     su2double threshold) {
    const su2double& nue = scalarVarI[0];
    const su2double nut = max(nue * var.fv1, 1e-10);
    const su2double delta = lengthScale / desConst;

    if (delta > 1e-10) {
      su2double tTurb = ct * pow(delta, 2) / nut;
      su2double tRat = valTimeStep / tTurb;

      su2double corrFac = 1.0;
      if (timeMarching == TimeMarching::DT_STEPPING_2ND) {
        corrFac = sqrt(0.5 * (1.0 + tRat) * (4.0 + tRat) / (2.0 + tRat));
      } else if (timeMarching == TimeMarching::DT_STEPPING_1ST) {
        corrFac = sqrt(1.0 + 0.5 * tRat);
      }

      su2double scaleFactor = 0.0;
      if (lesModeI > threshold)
        scaleFactor = 1.0 / tTurb * sqrt(2.0 / tRat) * corrFac;
      else
        tTurb = min(tTurb, 10.0 * valTimeStep);

      for (unsigned short iVar = 1; iVar < nVar; iVar++) {
        residual[iVar] = scaleFactor * stochSource[iVar - 1] - 1.0 / tTurb * scalarVarI[iVar];
        residual[iVar] *= volume;
      }

      for (unsigned short iVar = 1; iVar < nVar; iVar++) jacobianI[iVar][iVar] = -1.0 / tTurb * volume;
    }
  }

  /*!
   * \brief Include stochastic source term in the Spalart-Allmaras turbulence model equation (Stochastic Backscatter
   * Model).
   */
  inline void AddStochSource(const CConfig* config, CSAVariables& var, su2double& prod) {
    su2double cmag = ComputeStochRelaxFactor(config);
    su2double threshold = config->GetSBSParam().stochFdThreshold;

    su2double nut = scalarVarI[0] * var.fv1;
    su2double tke = 0.0;
    const su2double limiter = 5.0;
    if (lesModeI > threshold) tke = pow(nut / distI, 2);

    su2double r12 = -cmag * tke * scalarVarI[3];
    su2double r13 = +cmag * tke * scalarVarI[2];
    su2double r23 = -cmag * tke * scalarVarI[1];

    su2double rGradU = r12 * vorticityI[2] - r13 * vorticityI[1] + r23 * vorticityI[0];

    su2double ji3 = pow(var.ji, 3);
    su2double dfv1Dnut = 3.0 * var.fv1 * var.cv13 / (var.cv13 + ji3);
    su2double fac = 1.0 / (var.fv1 + scalarVarI[0] * dfv1Dnut);
    su2double stochProdNut = rGradU * distI * distI / (2.0 * scalarVarI[0]) * fac;
    stochProdNut *= sbsInBoxI;
    stochProdNut = max(-limiter * prod, min(limiter * prod, stochProdNut));

    prod += stochProdNut;
  }

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] nDim - Number of dimensions of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CSourceBaseTurbSA(unsigned short nDim, const CConfig* config)
      : CNumerics(nDim, (config->GetSBSParam().stochasticBackscatter && config->GetSBSParam().sbsCtau > 0.0) ? 4 : 1,
                  config),
        idx(nDim, config->GetnSpecies()),
        options(config->GetSAParsedOptions()),
        axisymmetric(config->GetAxisymmetric()),
        transitionLM(config->GetKindTransModel() == TurbTransModel::LM) {
    /*--- Setup the Jacobian pointer, we need to return su2double** but we know
     * the Jacobian is 1x1 so we use this trick to avoid heap allocation. ---*/
    /*--- Setup the Jacobian pointer (size increased for Stochastic Backscatter Model). ---*/
    for (unsigned short iVar = 0; iVar < 4; iVar++) jacobianI[iVar] = jacobianBuffer + 4 * iVar;
  }

  /*!
   * \brief Residual for source term integration.
   * \param[in] config - Definition of the particular problem.
   * \return A lightweight const-view (read-only) of the residual/flux and Jacobians.
   */
  ResidualType<> ComputeResidual(const CConfig* config) override {
    const auto& density = vI[idx.Density()];
    const auto& laminarViscosity = vI[idx.LaminarViscosity()];

    AD::StartPreacc();
    AD::SetPreaccIn(density, laminarViscosity, strainMagI, volume, distI, roughnessI);
    AD::SetPreaccIn(scalarVarI, nVar);
    AD::SetPreaccIn(vorticityI, 3);
    AD::SetPreaccIn(primVarGradI + idx.Velocity(), nDim, nDim);
    AD::SetPreaccIn(scalarVarGradI, nVar, nDim);
    AD::SetPreaccIn(stochSource, 3);

    /*--- Common auxiliary variables and constants of the model. ---*/
    CSAVariables var;

    for (unsigned short iVar = 0; iVar < 4; iVar++) {
      residual[iVar] = 0.0;
      for (unsigned short jVar = 0; jVar < 4; jVar++) {
        jacobianI[iVar][jVar] = 0.0;
      }
    }

    if (distI > 1e-10) {
      var.distI2 = pow(distI, 2);
      const su2double nu = laminarViscosity / density;
      var.invK2D2 = 1.0 / (var.k2 * var.distI2);

      /*--- Modified values for roughness, roughness_i = 0 for smooth walls and Ji remains the same.
       * Ref: Aupoix, B. and Spalart, P. R., "Extensions of the Spalart-Allmaras Turbulence Model to Account for Wall
       * Roughness," International Journal of Heat and Fluid Flow, Vol. 24, 2003, pp. 454-462.
       * See https://turbmodels.larc.nasa.gov/spalart.html#sarough for detailed explanation. ---*/
      var.ji = scalarVarI[0] / nu + var.cr1 * (roughnessI / (distI + EPS));
      var.dJi = 1.0 / nu;

      const su2double ji2 = pow(var.ji, 2);
      const su2double ji3 = ji2 * var.ji;

      if (config->GetSBSParam().stochasticBackscatter && lesModeI > config->GetSBSParam().stochFdThreshold) {
        var.fv1 = 1.0;
        var.dFv1 = 0.0;
      } else {
        var.fv1 = ji3 / (ji3 + var.cv13);
        var.dFv1 = 3 * ji2 * var.cv13 / (nu * pow(ji3 + var.cv13, 2));
      }

      /*--- Using a modified relation so as to not change the Shat that depends on fv2.
       * From NASA turb modeling resource and 2003 paper. ---*/
      if (config->GetSBSParam().stochasticBackscatter && lesModeI > config->GetSBSParam().stochFdThreshold) {
        var.fv2 = 0.0;
        var.dFv2 = 0.0;
      } else {
        var.fv2 = 1 - scalarVarI[0] / (nu + scalarVarI[0] * var.fv1);
        var.dFv2 = -(1 / nu - ji2 * var.dFv1) / pow(1 + var.ji * var.fv1, 2);
      }

      /*--- Evaluate Omega with a rotational correction term. ---*/

      Omega::get(vorticityI, nDim, primVarGradI + idx.Velocity(), var);

      /*--- Compute modified vorticity ---*/
      ModVort::get(scalarVarI[0], nu, var);
      var.invShat = 1.0 / var.shat;
      var.prod = var.shat;

      /*--- Dacles-Mariani et. al. rotation correction ("-R"). ---*/
      if (options.rot) {
        var.prod += var.cRot * min(0.0, strainMagI - var.omega);
        /*--- Do not allow negative production for SA-neg. ---*/
        if (scalarVarI[0] < 0) var.prod = abs(var.prod);
      }

      /*--- Compute ft2 term ---*/
      ft2::get(var);

      /*--- Compute auxiliary function r ---*/
      rFunc::get(scalarVarI[0], var);

      if (config->GetSBSParam().stochasticBackscatter && lesModeI > config->GetSBSParam().stochFdThreshold) {
        var.fw = 0.0;
        var.dFw = 0.0;
      } else {
        var.g = var.r + var.cw2 * (pow(var.r, 6) - var.r);
        var.g6 = pow(var.g, 6);
        var.glim = pow((1 + var.cw36) / (var.g6 + var.cw36), 1.0 / 6.0);
        var.fw = var.g * var.glim;
        var.dG = var.dR * (1 + var.cw2 * (6 * pow(var.r, 5) - 1));
        var.dFw = var.dG * var.glim * (1 - var.g6 / (var.g6 + var.cw36));
      }

      var.norm2Grad = GeometryToolbox::SquaredNorm(nDim, scalarVarGradI[0]);

      if (options.bc) {
        /*--- BC transition model (2020 revision). This should only be used with SA-noft2.
         * TODO: Consider making this part of the "SourceTerms" template. ---*/
        const su2double chi1 = 0.002;
        const su2double chi2 = 50.0;

        /*--- Turbulence intensity is u'/U so we multiply by 100 to get percentage. ---*/
        const su2double tu = 100.0 * config->GetTurbulenceIntensityFreeStream();
        const su2double nuT = scalarVarI[0] * var.fv1;

        const su2double reV = density * var.distI2 / laminarViscosity * var.omega;
        const su2double reTheta = reV / 2.193;
        /*--- Menter correlation. ---*/
        const su2double reThetaT = 803.73 * pow(tu + 0.6067, -1.027);

        const su2double term1 = sqrt(max(reTheta - reThetaT, 0.0) / (chi1 * reThetaT));
        const su2double term2 = sqrt(max((nuT * chi2) / nu, 0.0));
        const su2double termExponential = (term1 + term2);

        intermittencyEffI = 1.0 - exp(-termExponential);
        var.intermittency = intermittencyEffI;
        var.interDestrFactor = 1;

      } else if (transitionLM) {
        var.intermittency = intermittencyEffI;
        // Is wrong the reference from NASA?
        // Original max(min(gamma, 0.5), 1.0) always gives 1 as result.
        var.interDestrFactor = min(max(intermittencyI, 0.5), 1.0);

      } else {
        /*--- Do not modify the production. ---*/
        var.intermittency = 1.0;
        var.interDestrFactor = 1.0;
      }

      /*--- Compute production, destruction and jacobian ---*/
      su2double production = 0.0, destruction = 0.0;
      SourceTerms::get(scalarVarI[0], var, production, destruction, jacobianI[0][0]);

      if (config->GetSBSParam().stochasticBackscatter && config->GetSBSParam().stochSourceNu)
        AddStochSource(config, var, production);

      residual[0] = (production - destruction) * volume;

      if (axisymmetric) ResidualAxisymmetricDiffusion(var.sigma);

      jacobianI[0][0] *= volume;

      /*--- Compute residual for Langevin equations (Stochastic Backscatter Model). ---*/

      if (config->GetSBSParam().stochasticBackscatter && config->GetSBSParam().sbsCtau > 0.0) {
        const su2double desConst = config->GetConstDES();
        ResidualStochEquations(config->GetDeltaUnstTime(), config->GetSBSParam().sbsCtau, distI, desConst, var,
                               config->GetTimeMarching(), config->GetSBSParam().stochFdThreshold);
      }
    }

    AD::SetPreaccOut(residual, 4);
    AD::EndPreacc();

    return ResidualType<>(residual, jacobianI, nullptr);
  }
};

namespace detail {

/* =============================================================================
 * SPALART-ALLMARAS VARIATIONS AND CORRECTIONS
 * ============================================================================*/

/*!
 * \brief SA strain rate classes.
 * \ingroup SourceDiscr
 * \param[in] vorticity: Vorticity array.
 * \param[in] nDim: Problem dimension.
 * \param[in] velocity_grad: Velocity gradients.
 * \param[out] var: Common SA variables struct (to set Omega).
 */
struct Omega {
  /*! \brief Baseline. */
  struct Bsl {
    template <class MatrixType>
    static void get(const su2double* vorticity, unsigned short, const MatrixType&, CSAVariables& var) {
      var.omega = GeometryToolbox::Norm(3, vorticity);
    }
  };

  /*! \brief Edward. Here Omega is the Strain Rate. */
  struct Edw {
    template <class MatrixType>
    static void get(const su2double*, unsigned short nDim, const MatrixType& velocityGrad, CSAVariables& var) {
      su2double sbar = 0.0;
      for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
        for (unsigned short jDim = 0; jDim < nDim; ++jDim) {
          sbar += (velocityGrad[iDim][jDim] + velocityGrad[jDim][iDim]) * velocityGrad[iDim][jDim];
        }
      }
      for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
        sbar -= (2.0 / 3.0) * pow(velocityGrad[iDim][iDim], 2);
      }
      var.omega = sqrt(max(sbar, 0.0));
    }
  };
};

/*!
 * \brief SA classes to set the ft2 term and its derivative.
 * \ingroup SourceDiscr
 * \param[in,out] var: Common SA variables struct.
 */
struct Ft2 {
  /*! \brief No-ft2 term. */
  struct Zero {
    static void get(CSAVariables& var) {
      var.ft2 = 0.0;
      var.dFt2 = 0.0;
    }
  };

  /*! \brief Non-zero ft2 term according to the literature. */
  struct Nonzero {
    static void get(CSAVariables& var) {
      const su2double xsi2 = pow(var.ji, 2);
      var.ft2 = var.ct3 * exp(-var.ct4 * xsi2);
      var.dFt2 = -2.0 * var.ct4 * var.ji * var.ft2 * var.dJi;
    }
  };
};

/*!
 * \brief SA classes to compute the modified vorticity (\tilde{S}) and its derivative.
 * \ingroup SourceDiscr
 * \param[in] nue: SA variable.
 * \param[in] nu: Laminar viscosity.
 * \param[in,out] var: Common SA variables struct.
 */
struct ModVort {
  /*! \brief Baseline. */
  struct Bsl {
    static void get(const su2double& nue, const su2double& nu, CSAVariables& var) {
      const su2double sbar = nue * var.fv2 * var.invK2D2;
      const su2double c2 = 0.7, c3 = 0.9;

      /*--- Limiting of \hat{S} based on "Modifications and Clarifications for the Implementation of the
       * Spalart-Allmaras Turbulence Model" Note 1 option c in https://turbmodels.larc.nasa.gov/spalart.html ---*/
      const su2double dSbar = (var.fv2 + nue * var.dFv2) * var.invK2D2;
      if (sbar >= -c2 * var.omega) {
        var.shat = var.omega + sbar;
        var.dShat = dSbar;
      } else {
        const su2double num = var.omega * (c2 * c2 * var.omega + c3 * sbar);
        const su2double den = (c3 - 2 * c2) * var.omega - sbar;
        var.shat = var.omega + num / den;
        var.dShat = dSbar * (c3 * var.omega + num / den) / den;
      }
      if (var.shat <= 1e-10) {
        var.shat = 1e-10;
        var.dShat = 0.0;
      }
    }
  };

  /*! \brief Edward. */
  struct Edw {
    static void get(const su2double& nue, const su2double& nu, CSAVariables& var) {
      var.shat = max(var.omega * ((1.0 / max(var.ji, 1.0e-16)) + var.fv1), 1.0e-16);
      var.shat = max(var.shat, 1.0e-10);
      if (var.shat <= 1.0e-10) {
        var.dShat = 0.0;
      } else {
        var.dShat = -var.omega * pow(var.ji, -2) / nu + var.omega * var.dFv1;
      }
    }
  };

  /*! \brief Negative. */
  struct Neg {
    static void get(const su2double& nue, const su2double& nu, CSAVariables& var) {
      if (nue > 0.0) {
        // Baseline solution
        Bsl::get(nue, nu, var);
      } else {
        var.shat = var.omega;
        var.dShat = 0.0;
      }
      /*--- Don't check whether Sbar <>= -cv2*S.
       * Steven R. Allmaras, Forrester T. Johnson and Philippe R. Spalart -
       * "Modifications and Clarifications for the Implementation of the Spalart-Allmaras Turbulence Model" eq. 12
       * No need for Sbar ---*/
    }
  };
};

/*!
 * \brief SA auxiliary function r and its derivative.
 * \ingroup SourceDiscr
 * \param[in] nue: SA variable.
 * \param[in,out] var: Common SA variables struct.
 */
struct R {
  /*! \brief Baseline. */
  struct Bsl {
    static void get(const su2double& nue, CSAVariables& var) {
      var.r = min(nue * var.invShat * var.invK2D2, 10.0);
      var.dR = (var.shat - nue * var.dShat) * pow(var.invShat, 2) * var.invK2D2;
      if (var.r >= 10.0) var.dR = 0.0;
    }
  };

  /*! \brief Edward. */
  struct Edw {
    static void get(const su2double& nue, CSAVariables& var) {
      var.r = min(nue * var.invShat * var.invK2D2, 10.0);
      var.r = tanh(var.r) / tanh(1.0);

      var.dR = (var.shat - nue * var.dShat) * pow(var.invShat, 2) * var.invK2D2;
      var.dR = (1 - pow(tanh(var.r), 2.0)) * (var.dR) / tanh(1.0);
    }
  };
};

/*!
 * \brief SA source terms classes: production and destruction term and their derivative.
 * \note Quadratic diffusion is included in the viscous fluxes.
 * \ingroup SourceDiscr
 * \param[in] nue: SA variable.
 * \param[in] var: Common SA variables struct.
 * \param[out] production: Production term.
 * \param[out] destruction: Destruction term.
 * \param[out] jacobian: Derivative of the combined source term wrt nue.
 */
struct SourceTerms {
  /*! \brief Baseline (Original SA model). */
  struct Bsl {
    static void get(const su2double& nue, const CSAVariables& var, su2double& production, su2double& destruction,
                    su2double& jacobian) {
      ComputeProduction(nue, var, production, jacobian);
      ComputeDestruction(nue, var, destruction, jacobian);
    }

    static void ComputeProduction(const su2double& nue, const CSAVariables& var, su2double& production,
                                  su2double& jacobian) {
      const su2double factor = var.intermittency * var.cb1;
      production = factor * (1.0 - var.ft2) * var.prod * nue;
      jacobian += factor * (-var.prod * nue * var.dFt2 + (1.0 - var.ft2) * (nue * var.dShat + var.prod));
    }

    static void ComputeDestruction(const su2double& nue, const CSAVariables& var, su2double& destruction,
                                   su2double& jacobian) {
      const su2double cb1K2 = var.cb1 / var.k2;
      const su2double factor = var.cw1 * var.fw - cb1K2 * var.ft2;
      destruction = var.interDestrFactor * factor * pow(nue, 2) / var.distI2;
      jacobian -=
          var.interDestrFactor * ((var.cw1 * var.dFw - cb1K2 * var.dFt2) * pow(nue, 2) + factor * 2 * nue) / var.distI2;
    }
  };

  /*! \brief Negative. */
  struct Neg {
    static void get(const su2double& nue, const CSAVariables& var, su2double& production, su2double& destruction,
                    su2double& jacobian) {
      if (nue > 0.0) {
        Bsl::get(nue, var, production, destruction, jacobian);
      } else {
        ComputeProduction(nue, var, production, jacobian);
        ComputeDestruction(nue, var, destruction, jacobian);
      }
    }

    static void ComputeProduction(const su2double& nue, const CSAVariables& var, su2double& production,
                                  su2double& jacobian) {
      const su2double dPDnu = var.intermittency * var.cb1 * (1.0 - var.ct3) * var.prod;
      production = dPDnu * nue;
      jacobian += dPDnu;
    }

    static void ComputeDestruction(const su2double& nue, const CSAVariables& var, su2double& destruction,
                                   su2double& jacobian) {
      /*--- The destruction when nue < 0 is added instead of the usual subtraction, hence the negative sign. ---*/
      const su2double dDDnu = -var.cw1 * nue / var.distI2;
      destruction = dDDnu * nue * var.interDestrFactor;
      jacobian -= 2 * dDDnu * var.interDestrFactor;
    }
  };
};

/* =============================================================================
 * SPALART-ALLMARAS ADDITIONAL SOURCE TERMS DECORATORS
 * ============================================================================*/

/*!
 * \class CCompressibilityCorrection
 * \ingroup SourceDiscr
 * \brief Mixing Layer Compressibility Correction (SA-comp).
 */
template <class ParentClass>
class CCompressibilityCorrection final : public ParentClass {
 private:
  using ParentClass::gamma;
  using ParentClass::idx;
  using ParentClass::nDim;
  using ParentClass::primVarGradI;
  using ParentClass::scalarVarI;
  using ParentClass::vI;
  using ParentClass::volume;

  using ResidualType = typename ParentClass::template ResidualType<>;

  const su2double c5 = 3.5;

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] nDim - Number of dimensions of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CCompressibilityCorrection(unsigned short nDim, const CConfig* config) : ParentClass(nDim, config) {}

  /*!
   * \brief Residual for source term integration.
   * \param[in] config - Definition of the particular problem.
   * \return A lightweight const-view (read-only) of the residual/flux and Jacobians.
   */
  ResidualType ComputeResidual(const CConfig* config) override {
    /*--- Residual from standard SA ---*/
    ParentClass::ComputeResidual(config);

    /*--- Compressibility Correction term ---*/
    const auto& pressure = vI[idx.Pressure()];
    const auto& density = vI[idx.Density()];
    const su2double soundSpeed = sqrt(pressure * gamma / density);
    su2double auxCc = 0;
    for (unsigned short iDim = 0; iDim < nDim; ++iDim) {
      for (unsigned short jDim = 0; jDim < nDim; ++jDim) {
        auxCc += pow(primVarGradI[idx.Velocity() + iDim][jDim], 2);
      }
    }
    const su2double dCompCorrection = 2.0 * c5 * scalarVarI[0] / pow(soundSpeed, 2) * auxCc * volume;
    const su2double compCorrection = 0.5 * scalarVarI[0] * dCompCorrection;

    /*--- Axisymmetric contribution ---*/
    if (this->axisymmetric && this->coordI[1] > EPS) {
      const su2double yinv = 1.0 / this->coordI[1];
      const su2double nue = scalarVarI[0];
      const su2double v = vI[idx.Velocity() + 1];

      const su2double dAxiCorrection = 2.0 * c5 * nue * pow(v * yinv / soundSpeed, 2) * volume;
      const su2double axiCorrection = 0.5 * nue * dAxiCorrection;

      this->residual[0] -= axiCorrection;
      this->jacobianI[0][0] -= dAxiCorrection;
    }

    this->residual[0] -= compCorrection;
    this->jacobianI[0][0] -= dCompCorrection;

    return ResidualType(this->residual, this->jacobianI, nullptr);
  }
};

/* =============================================================================
 * HELPERS TO INSTANTIATE THE SA BASE CLASS
 * ============================================================================*/

template <class FlowIndices>
struct BaselineSA {
  template <class Ft2>
  using type = CSourceBaseTurbSA<FlowIndices, Omega::Bsl, Ft2, ModVort::Bsl, R::Bsl, SourceTerms::Bsl>;
};

template <class FlowIndices>
struct NegativeSA {
  template <class Ft2>
  using type = CSourceBaseTurbSA<FlowIndices, Omega::Bsl, Ft2, ModVort::Neg, R::Bsl, SourceTerms::Neg>;
};

template <class FlowIndices>
struct EdwardsSA {
  template <class Ft2>
  using type = CSourceBaseTurbSA<FlowIndices, Omega::Edw, Ft2, ModVort::Edw, R::Edw, SourceTerms::Bsl>;
};

template <class BaseType, class... Ts>
CNumerics* AddCompressibilityCorrection(bool useComp, Ts... args) {
  if (useComp) {
    return new detail::CCompressibilityCorrection<BaseType>(args...);
  } else {
    return new BaseType(args...);
  }
}

template <class BaseType, class... Ts>
CNumerics* SAFactoryImpl(bool useFt2, Ts... args) {
  if (useFt2) {
    return AddCompressibilityCorrection<typename BaseType::template type<Ft2::Nonzero>>(args...);
  } else {
    return AddCompressibilityCorrection<typename BaseType::template type<Ft2::Zero>>(args...);
  }
}

}  // namespace detail

/*!
 * \brief Creates an SA source based on the version and modifications/correction in the config.
 * \ingroup SourceDiscr
 */
template <class FlowIndices>
CNumerics* SAFactory(unsigned short nDim, const CConfig* config) {
  const auto options = config->GetSAParsedOptions();

  switch (options.version) {
    case SaOptions::NONE:
      return detail::SAFactoryImpl<detail::BaselineSA<FlowIndices>>(options.ft2, options.comp, nDim, config);
    case SaOptions::NEG:
      return detail::SAFactoryImpl<detail::NegativeSA<FlowIndices>>(options.ft2, options.comp, nDim, config);
    case SaOptions::EDW:
      return detail::SAFactoryImpl<detail::EdwardsSA<FlowIndices>>(options.ft2, options.comp, nDim, config);
    default:
      break;
  }
  return nullptr;
}

/*!
 * \class CSourcePieceWise_TurbSST
 * \ingroup SourceDiscr
 * \brief Class for integrating the source terms of the Menter SST turbulence model equations.
 */
template <class FlowIndices>
class CSourcePieceWiseTurbSST final : public CNumerics {
 private:
  const FlowIndices idx; /*!< \brief Object to manage the access to the flow primitives. */
  const bool sustainingTerms = false;
  const bool axisymmetric = false;

  /*--- Closure constants ---*/
  const su2double sigmaK1, sigmaK2, sigmaW1, sigmaW2, beta1, beta2, betaStar, a1, alfa1, alfa2;
  const su2double prodLimConst;

  /*--- Ambient values for SST-SUST. ---*/
  const su2double kAmb, omegaAmb;

  su2double f1I, f2I, cDkwI;
  su2double residual[2];
  su2double* jacobianI[2];
  su2double jacobianBuffer[4];  /// Static storage for the Jacobian (which needs to be pointer for return type).

  /*!
   * \brief Get strain magnitude based on perturbed reynolds stress matrix.
   * \param[in] turbKe: turbulent kinetic energy of the node.
   */
  inline su2double PerturbedStrainMag(su2double turbKe) const {
    /*--- Compute norm of perturbed strain rate tensor. ---*/

    su2double perturbedStrainMag = 0;
    for (unsigned short iDim = 0; iDim < nDim; iDim++) {
      for (unsigned short jDim = 0; jDim < nDim; jDim++) {
        su2double strainRateIj = meanPerturbedRSM[iDim][jDim] - TWO3 * turbKe * delta[iDim][jDim];
        strainRateIj = -strainRateIj * densityI / (2 * eddyViscosityI);

        perturbedStrainMag += pow(strainRateIj, 2.0);
      }
    }
    return sqrt(2.0 * perturbedStrainMag);
  }

  /*!
   * \brief Add contribution from convection and diffusion due to axisymmetric formulation to 2D residual
   */
  inline void ResidualAxisymmetricConvectionDiffusion(su2double alfaBlended, su2double zeta) {
    if (coordI[1] < EPS) return;

    const su2double yinv = 1.0 / coordI[1];
    const su2double rhov = densityI * vI[idx.Velocity() + 1];
    const su2double& k = scalarVarI[0];
    const su2double& w = scalarVarI[1];

    /*--- Compute blended constants ---*/
    const su2double sigmaKI = f1I * sigmaK1 + (1.0 - f1I) * sigmaK2;
    const su2double sigmaWI = f1I * sigmaW1 + (1.0 - f1I) * sigmaW2;

    /*--- Convection-Diffusion ---*/
    const su2double cdkAxi = rhov * k - (laminarViscosityI + sigmaKI * eddyViscosityI) * scalarVarGradI[0][1];
    const su2double cdwAxi = rhov * w - (laminarViscosityI + sigmaWI * eddyViscosityI) * scalarVarGradI[1][1];

    /*--- Add terms to the residuals ---*/

    residual[0] -= yinv * volume * cdkAxi;
    residual[1] -= yinv * volume * cdwAxi;

    jacobianI[0][0] -= yinv * volume * rhov;
    jacobianI[0][1] -= 0.0;
    jacobianI[1][0] -= 0.0;
    jacobianI[1][1] -= yinv * volume * rhov;
  }

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] constants - SST model constants.
   * \param[in] kineInf - Freestream k, for SST with sustaining terms.
   * \param[in] omegaInf - Freestream w, for SST with sustaining terms.
   * \param[in] config - Definition of the particular problem.
   */
  CSourcePieceWiseTurbSST(unsigned short valNDim, unsigned short, const su2double* constants, su2double kineInf,
                          su2double omegaInf, const CConfig* config)
      : CNumerics(valNDim, 2, config),
        idx(valNDim, config->GetnSpecies()),
        axisymmetric(config->GetAxisymmetric()),
        sigmaK1(constants[0]),
        sigmaK2(constants[1]),
        sigmaW1(constants[2]),
        sigmaW2(constants[3]),
        beta1(constants[4]),
        beta2(constants[5]),
        betaStar(constants[6]),
        a1(constants[7]),
        alfa1(constants[8]),
        alfa2(constants[9]),
        prodLimConst(constants[10]),
        kAmb(kineInf),
        omegaAmb(omegaInf) {
    /*--- "Allocate" the Jacobian using the static buffer. ---*/
    jacobianI[0] = jacobianBuffer;
    jacobianI[1] = jacobianBuffer + 2;
  }

  /*!
   * \brief Set the value of the first blending function.
   * \param[in] f1i - Value of the first blending function at point i.
   * \param[in] Not used.
   */
  inline void SetF1blending(su2double f1i, su2double) override { f1I = f1i; }

  /*!
   * \brief Set the value of the second blending function.
   * \param[in] f2i - Value of the second blending function at point i.
   */
  inline void SetF2blending(su2double f2i) override { f2I = f2i; }

  /*!
   * \brief Set the value of the cross diffusion for the SST model.
   * \param[in] valCDkwI - Value of the cross diffusion at point i.
   */
  inline void SetCrossDiff(su2double valCDkwI) override { cDkwI = valCDkwI; }

  /*!
   * \brief Residual for source term integration.
   * \param[in] config - Definition of the particular problem.
   * \return A lightweight const-view (read-only) of the residual/flux and Jacobians.
   */
  ResidualType<> ComputeResidual(const CConfig* config) override {
    AD::StartPreacc();
    AD::SetPreaccIn(strainMagI);
    AD::SetPreaccIn(scalarVarI, nVar);
    AD::SetPreaccIn(scalarVarGradI, nVar, nDim);
    AD::SetPreaccIn(volume);
    AD::SetPreaccIn(distI);
    AD::SetPreaccIn(f1I);
    AD::SetPreaccIn(f2I);
    AD::SetPreaccIn(primVarGradI, nDim + idx.Velocity(), nDim);
    AD::SetPreaccIn(vorticityI, 3);
    AD::SetPreaccIn(vI[idx.Density()], vI[idx.LaminarViscosity()], vI[idx.EddyViscosity()]);
    AD::SetPreaccIn(vI[idx.Velocity() + 1]);
    AD::SetPreaccIn(vI[idx.SoundSpeed()]);

    densityI = vI[idx.Density()];
    laminarViscosityI = vI[idx.LaminarViscosity()];
    eddyViscosityI = vI[idx.EddyViscosity()];

    residual[0] = 0.0;
    residual[1] = 0.0;
    jacobianI[0][0] = 0.0;
    jacobianI[0][1] = 0.0;
    jacobianI[1][0] = 0.0;
    jacobianI[1][1] = 0.0;

    /*--- Computation of blended constants for the source terms ---*/

    const su2double alfaBlended = f1I * alfa1 + (1.0 - f1I) * alfa2;
    const su2double betaBlended = f1I * beta1 + (1.0 - f1I) * beta2;

    su2double effIntermittency = 1.0;

    if (config->GetKindTransModel() == TurbTransModel::LM) {
      AD::SetPreaccIn(intermittencyEffI);
      effIntermittency = intermittencyEffI;
    }

    if (distI > 1e-10) {
      su2double diverg = 0.0;
      for (unsigned short iDim = 0; iDim < nDim; iDim++) diverg += primVarGradI[iDim + idx.Velocity()][iDim];
      if (axisymmetric && coordI[1] > EPS) {
        AD::SetPreaccIn(coordI[1]);
        diverg += vI[idx.Velocity() + 1] / coordI[1];
      }

      /*--- If using UQ methodolgy, calculate production using perturbed Reynolds stress matrix ---*/

      const su2double vorticityMag = GeometryToolbox::Norm(3, vorticityI);
      su2double pBase = 0;
      su2double zetaFMt = 0.0;
      const su2double mt = sqrt(2.0 * scalarVarI[0]) / vI[idx.SoundSpeed()];

      /*--- Apply production term modifications ---*/
      switch (sstParsedOptions.production) {
        case SstOptions::UQ:
          ComputePerturbedRSM(nDim, eigValComp, uqPermute, uqDeltaB, uqUrlx, primVarGradI + idx.Velocity(), densityI,
                              eddyViscosityI, scalarVarI[0], meanPerturbedRSM);
          pBase = PerturbedStrainMag(scalarVarI[0]);
          break;

        case SstOptions::V:
          pBase = vorticityMag;
          break;

        case SstOptions::KL:
          pBase = sqrt(strainMagI * vorticityMag);
          break;

        case SstOptions::COMP_WILCOX:
          pBase = strainMagI;
          if (mt >= 0.25) {
            zetaFMt = 2.0 * (mt * mt - 0.25 * 0.25);
          }
          break;

        case SstOptions::COMP_SARKAR:
          pBase = strainMagI;
          if (mt >= 0.25) {
            zetaFMt = 0.5 * (mt * mt);
          }
          break;

        default:
          /*--- Base production term for SST-1994 and SST-2003 ---*/
          pBase = strainMagI;
          break;
      }

      /*--- Production limiter. ---*/
      const su2double prodLimit = prodLimConst * betaStar * densityI * scalarVarI[1] * scalarVarI[0];

      su2double p = eddyViscosityI * pow(pBase, 2);
      su2double pk = max(0.0, min(p, prodLimit));

      const auto& eddyViscVar = sstParsedOptions.version == SstOptions::V1994 ? vorticityMag : strainMagI;
      const su2double zeta = max(scalarVarI[1], eddyViscVar * f2I / a1);

      /*--- Production limiter only for V2003, recompute for V1994. ---*/
      su2double pw;
      if (sstParsedOptions.version == SstOptions::V1994) {
        pw = alfaBlended * densityI * pow(pBase, 2);
      } else {
        pw = (alfaBlended * densityI / eddyViscosityI) * pk;
      }

      /*--- Sustaining terms, if desired. Note that if the production terms are
            larger equal than the sustaining terms, the original formulation is
            obtained again. This is in contrast to the version in literature
            where the sustaining terms are simply added. This latter approach could
            lead to problems for very big values of the free-stream turbulence
            intensity. ---*/
      if (sstParsedOptions.sust) {
        const su2double sustK = betaStar * densityI * kAmb * omegaAmb;
        const su2double sustW = betaBlended * densityI * omegaAmb * omegaAmb;
        pk = max(pk, sustK);
        pw = max(pw, sustW);
      }

      if (sstParsedOptions.production == SstOptions::COMP_SARKAR) {
        const su2double dilatationSarkar =
            -0.15 * pk * mt + 0.2 * betaStar * (1.0 + zetaFMt) * densityI * scalarVarI[1] * scalarVarI[0] * mt * mt;
        pk += dilatationSarkar;
      }

      /*--- Dissipation ---*/

      su2double dk = betaStar * densityI * scalarVarI[1] * scalarVarI[0] * (1.0 + zetaFMt);
      su2double dw = betaBlended * densityI * scalarVarI[1] * scalarVarI[1] * (1.0 - 0.09 / betaBlended * zetaFMt);

      /*--- LM model coupling with production and dissipation term for k transport equation---*/
      if (config->GetKindTransModel() == TurbTransModel::LM) {
        pk = pk * effIntermittency;
        dk = min(max(effIntermittency, 0.1), 1.0) * dk;
      }

      /*--- Add the production terms to the residuals. ---*/

      residual[0] += pk * volume;
      residual[1] += pw * volume;

      /*--- Add the dissipation  terms to the residuals.---*/

      residual[0] -= dk * volume;
      residual[1] -= dw * volume;

      /*--- Cross diffusion is included in the viscous fluxes, not this source term. ---*/

      /*--- Contribution due to 2D axisymmetric formulation ---*/

      if (axisymmetric) ResidualAxisymmetricConvectionDiffusion(alfaBlended, zeta);

      /*--- Implicit part ---*/

      jacobianI[0][0] = -betaStar * scalarVarI[1] * volume * (1.0 + zetaFMt);
      jacobianI[0][1] = -betaStar * scalarVarI[0] * volume * (1.0 + zetaFMt);
      jacobianI[1][0] = 0.0;
      jacobianI[1][1] = -2.0 * betaBlended * scalarVarI[1] * volume * (1.0 - 0.09 / betaBlended * zetaFMt);
    }

    AD::SetPreaccOut(residual, nVar);
    AD::EndPreacc();

    return ResidualType<>(residual, jacobianI, nullptr);
  }
};
