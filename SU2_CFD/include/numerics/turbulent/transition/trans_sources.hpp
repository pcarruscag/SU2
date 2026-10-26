/*!
 * \file trans_sources.hpp
 * \brief Numerics classes for integration of source terms in transition problems.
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
#include "../../../../../Common/include/toolboxes/geometry_toolbox.hpp"
#include "../../scalar/scalar_sources.hpp"
#include "./trans_correlations.hpp"

/*!
 * \class CSourcePieceWise_TranLM
 * \brief Class for integrating the source terms of the LM transition model equations.
 * \ingroup SourceDiscr
 * \author S. Kang.
 */
template <class FlowIndices>
class CSourcePieceWiseTransLM final : public CNumerics {
 private:
  const FlowIndices idx; /*!< \brief Object to manage the access to the flow primitives. */

  const LMParsedOptions options;

  /*--- LM Closure constants ---*/
  const su2double cE1 = 1.0;
  const su2double cA1 = 2.0;
  const su2double cE2 = 50.0;
  const su2double cA2 = 0.06;
  const su2double sigmaf = 1.0;
  const su2double s1 = 2.0;
  const su2double cTheta = 0.03;
  const su2double cCF = 0.6;
  const su2double sigmat = 2.0;

  TurbFamily turbFamily;
  su2double hRoughness;

  su2double intermittencySep = 1.0;
  su2double intermittencyEff = 1.0;

  su2double residual[2];
  su2double* jacobianI[2];
  su2double jacobianBuffer[4];  // Static storage for the Jacobian (which needs to be pointer for return type).

  TransLMCorrelations transCorrelations;

 public:
  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CSourcePieceWiseTransLM(unsigned short valNDim, unsigned short valNVar, const CConfig* config)
      : CNumerics(valNDim, 2, config), idx(valNDim, config->GetnSpecies()), options(config->GetLMParsedOptions()){
    /*--- "Allocate" the Jacobian using the static buffer. ---*/
    jacobianI[0] = jacobianBuffer;
    jacobianI[1] = jacobianBuffer + 2;

    turbFamily = TurbModelFamily(config->GetKindTurbModel());

    hRoughness = config->GethRoughness();

    transCorrelations.SetOptions(options);

  }

  /*!
   * \brief Residual for source term integration.
   * \param[in] config - Definition of the particular problem.
   * \return A lightweight const-view (read-only) of the residual/flux and Jacobians.
   */
  ResidualType<> ComputeResidual(const CConfig* config) override {
    /*--- ScalarVar[0] = k, ScalarVar[0] = w, TransVar[0] = gamma, and TransVar[0] = ReThetaT ---*/
    /*--- dU/dx = PrimVar_Grad[1][0] ---*/
    AD::StartPreacc();
    AD::SetPreaccIn(strainMagI);
    AD::SetPreaccIn(scalarVarI, nVar);
    AD::SetPreaccIn(scalarVarGradI, nVar, nDim);
    AD::SetPreaccIn(transVarI, nVar);
    AD::SetPreaccIn(transVarGradI, nVar, nDim);
    AD::SetPreaccIn(volume);
    AD::SetPreaccIn(distI);
    AD::SetPreaccIn(&vI[idx.Velocity()], nDim);
    AD::SetPreaccIn(primVarGradI, nDim + idx.Velocity(), nDim);
    AD::SetPreaccIn(vorticityI, 3);

    su2double vorticityMag =
        sqrt(vorticityI[0] * vorticityI[0] + vorticityI[1] * vorticityI[1] + vorticityI[2] * vorticityI[2]);

    const su2double velU = vI[idx.Velocity()];
    const su2double velV = vI[1 + idx.Velocity()];
    const su2double velW = (nDim == 3) ? vI[2 + idx.Velocity()] : 0.0;

    const su2double velocityMag = sqrt(velU * velU + velV * velV + velW * velW);

    AD::SetPreaccIn(vI[idx.Density()], vI[idx.LaminarViscosity()], vI[idx.EddyViscosity()]);

    densityI = vI[idx.Density()];
    laminarViscosityI = vI[idx.LaminarViscosity()];
    eddyViscosityI = vI[idx.EddyViscosity()];

    residual[0] = 0.0;
    residual[1] = 0.0;
    jacobianI[0][0] = 0.0;
    jacobianI[0][1] = 0.0;
    jacobianI[1][0] = 0.0;
    jacobianI[1][1] = 0.0;

    if (distI > 1e-10) {
      su2double tu = 1.0;
      if (turbFamily == TurbFamily::KW) tu = max(100.0 * sqrt(2.0 * scalarVarI[0] / 3.0) / velocityMag, 0.027);
      if (turbFamily == TurbFamily::SA) tu = config->GetTurbulenceIntensityFreeStream() * 100;

      /*--- Corr_RetC correlation*/
      const su2double corrRec = transCorrelations.ReThetaCCorrelations(tu, transVarI[1]);

      /*--- fLength correlation*/
      const su2double corrFLength = transCorrelations.FLengthCorrelations(tu, transVarI[1]);

      /*--- fLength ---*/
      su2double fLength = 0.0;
      if (turbFamily == TurbFamily::KW) {
        const su2double rOmega = densityI * distI * distI * scalarVarI[1] / laminarViscosityI;
        const su2double fSub = exp(-pow(rOmega / 200.0, 2));
        fLength = corrFLength * (1. - fSub) + 40.0 * fSub;
      }
      if (turbFamily == TurbFamily::SA) fLength = corrFLength;

      /*--- fOnset ---*/
      su2double rT = 1.0;
      if (turbFamily == TurbFamily::KW) rT = densityI * scalarVarI[0] / laminarViscosityI / scalarVarI[1];
      if (turbFamily == TurbFamily::SA) rT = eddyViscosityI / laminarViscosityI;

      const su2double reV = densityI * distI * distI * strainMagI / laminarViscosityI;
      const su2double fOnset1 = reV / (2.193 * corrRec);
      su2double fOnset2 = 1.0;
      su2double fOnset3 = 1.0;
      if (turbFamily == TurbFamily::KW) {
        fOnset2 = min(max(fOnset1, pow(fOnset1, 4.0)), 2.0);
        fOnset3 = max(1.0 - pow(rT / 2.5, 3.0), 0.0);
      }
      if (turbFamily == TurbFamily::SA) {
        fOnset2 = min(max(fOnset1, pow(fOnset1, 4.0)), 4.0);
        fOnset3 = max(2.0 - pow(rT / 2.5, 3.0), 0.0);
      }
      const su2double fOnset = max(fOnset2 - fOnset3, 0.0);

      /*-- Gradient of velocity magnitude ---*/

      su2double dUDx = 0.5 / velocityMag * (2. * velU * primVarGradI[1][0] + 2. * velV * primVarGradI[2][0]);
      if (nDim == 3) dUDx += 0.5 / velocityMag * (2. * velW * primVarGradI[3][0]);

      su2double dUDy = 0.5 / velocityMag * (2. * velU * primVarGradI[1][1] + 2. * velV * primVarGradI[2][1]);
      if (nDim == 3) dUDy += 0.5 / velocityMag * (2. * velW * primVarGradI[3][1]);

      su2double dUDz = 0.0;
      if (nDim == 3)
        dUDz =
            0.5 / velocityMag *
            (2. * velU * primVarGradI[1][2] + 2. * velV * primVarGradI[2][2] + 2. * velW * primVarGradI[3][2]);

      su2double duDs = velU / velocityMag * dUDx + velV / velocityMag * dUDy;
      if (nDim == 3) duDs += velW / velocityMag * dUDz;

      /*-- Calculate blending function fTheta --*/
      su2double timeScale = 500.0 * laminarViscosityI / densityI / velocityMag / velocityMag;
      if (options.lm2015)
        timeScale = min(timeScale,
                         densityI * localGridLengthI * localGridLengthI / (laminarViscosityI + eddyViscosityI));
      const su2double thetaBl = transVarI[1] * laminarViscosityI / densityI / velocityMag;
      const su2double deltaBl = 7.5 * thetaBl;
      const su2double delta = 50.0 * vorticityMag * distI / velocityMag * deltaBl + 1e-20;

      su2double fWake = 0.0;
      if (turbFamily == TurbFamily::KW) {
        const su2double reOmega = densityI * scalarVarI[1] * distI * distI / laminarViscosityI;
        fWake = exp(-pow(reOmega / (1.0e+05), 2));
      }
      if (turbFamily == TurbFamily::SA) fWake = 1.0;

      const su2double var1 = (transVarI[0] - 1.0 / cE2) / (1.0 - 1.0 / cE2);
      const su2double var2 = 1.0 - pow(var1, 2.0);
      const su2double fTheta = min(max(fWake * exp(-pow(distI / delta, 4)), var2), 1.0);
      const su2double fTurb = exp(-pow(rT / 4, 4));

      su2double fTheta2 = 0.0;
      if (options.lm2015)
        fTheta2 = min(fWake * exp(-pow(distI / delta, 4.0)), 1.0);

      /*--- corrRet correlation*/
      const su2double corrRetLim = 20.0;
      su2double fLambda = 1.0;

      su2double rethetaError = 200.0, rethetaOld = 0.0;
      su2double lambda = 0.0;
      su2double corrRet = 20.0;

      for (int iter = 0; iter < 100; iter++) {
        su2double theta = corrRet * laminarViscosityI / densityI / velocityMag;
        lambda = densityI * theta * theta / laminarViscosityI * duDs;
        lambda = min(max(-0.1, lambda), 0.1);

        if (lambda <= 0.0) {
          fLambda = 1. - (-12.986 * lambda - 123.66 * lambda * lambda - 405.689 * lambda * lambda * lambda) *
                              exp(-pow(tu / 1.5, 1.5));
        } else {
          fLambda = 1. + 0.275 * (1. - exp(-35. * lambda)) * exp(-tu / 0.5);
        }

        if (tu <= 1.3) {
          corrRet = fLambda * (1173.51 - 589.428 * tu + 0.2196 / tu / tu);
        } else {
          corrRet = 331.5 * fLambda * pow(tu - 0.5658, -0.671);
        }
        corrRet = max(corrRet, corrRetLim);

        rethetaError = fabs(rethetaOld - corrRet) / rethetaOld;

        if (rethetaError < 0.0000001) {
          break;
        }

        rethetaOld = corrRet;
      }

      /*-- Corr_RetT_SCF Correlations--*/
      su2double reThetatSCF = 0.0;
      if (options.lm2015) {
        su2double velocityNormalized[3];
        velocityNormalized[0] = velU / velocityMag;
        velocityNormalized[1] = velV / velocityMag;
        if (nDim == 3) velocityNormalized[2] = velW / velocityMag;

        su2double streamwiseVort = 0.0;
        for (auto iDim = 0u; iDim < nDim; iDim++) {
          streamwiseVort += velocityNormalized[iDim] * vorticityI[iDim];
        }
        streamwiseVort = abs(streamwiseVort);

        const su2double hCf = streamwiseVort * distI / velocityMag;
        const su2double deltaHCF = hCf * (1.0 + min(eddyViscosityI / laminarViscosityI, 0.4));
        const su2double deltaHCFMinus = max(-1.0 * (0.1066 - deltaHCF), 0.0);
        const su2double deltaHCFPlus = max(0.1066 - deltaHCF, 0.0);
        const su2double fDeltaHCFMinus = 75.0 * tanh(deltaHCFMinus / 0.0125);
        const su2double fDeltaHCFPlus = 6200 * deltaHCFPlus + 50000 * deltaHCFPlus * deltaHCFPlus;

        const su2double toll = 1e-5;
        su2double error = toll + 1.0;
        su2double thetatSCF = 0.0;
        su2double rethetatSCFOld = 20.0;
        const int nMax = 100;

        int iter;
        for (iter = 0; iter < nMax && error > toll; iter++) {
          thetatSCF = rethetatSCFOld * laminarViscosityI / (densityI * (velocityMag / 0.82));
          thetatSCF = max(1e-20, thetatSCF);

          reThetatSCF = -35.088 * log(hRoughness / thetatSCF) + 319.51 + fDeltaHCFPlus - fDeltaHCFMinus;

          error = abs(reThetatSCF - rethetatSCFOld) / rethetatSCFOld;

          rethetatSCFOld = reThetatSCF;
        }
      }

      /*-- production term of Intermeittency(Gamma) --*/
      const su2double pg =
          fLength * cA1 * densityI * strainMagI * sqrt(fOnset * transVarI[0]) * (1.0 - cE1 * transVarI[0]);

      /*-- destruction term of Intermeittency(Gamma) --*/
      const su2double dg = cA2 * densityI * vorticityMag * transVarI[0] * fTurb * (cE2 * transVarI[0] - 1.0);

      /*-- production term of ReThetaT --*/
      const su2double pRethetat = cTheta * densityI / timeScale * (corrRet - transVarI[1]) * (1.0 - fTheta);

      /*-- destruction term of ReThetaT --*/
      // It should not be with the minus sign but I put for consistency
      su2double dRethetat = 0.0;
      if (options.lm2015)
        dRethetat = -cTheta * (densityI / timeScale) * cCF * min(reThetatSCF - transVarI[1], 0.0) * fTheta2;

      /*--- Source ---*/
      residual[0] += (pg - dg) * volume;
      residual[1] += (pRethetat - dRethetat) * volume;

      /*--- Implicit part ---*/
      jacobianI[0][0] = (fLength * cA1 * strainMagI * sqrt(fOnset) *
                              (0.5 * pow(transVarI[0], -0.5) - 1.5 * cE1 * pow(transVarI[0], 0.5)) -
                          cA2 * vorticityMag * fTurb * (2.0 * cE2 * transVarI[0] - 1.0)) *
                         volume;
      jacobianI[0][1] = 0.0;
      jacobianI[1][0] = 0.0;
      jacobianI[1][1] = -cTheta / timeScale * (1.0 - fTheta) * volume;
      if (options.lm2015 && reThetatSCF - transVarI[1] < 0)
        jacobianI[1][1] += (cTheta / timeScale) * cCF * fTheta2 * volume;
    }

    AD::SetPreaccOut(residual, nVar);
    AD::EndPreacc();

    return ResidualType<>(residual, jacobianI, nullptr);
  }
};
