/*!
 * \file CAdjFlowOutput.cpp
 * \brief Main subroutines for flow discrete adjoint output
 * \author T. Kattmann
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

#include "../../include/output/CAdjFlowOutput.hpp"

#include "../../include/solvers/CSolver.hpp"

CAdjFlowOutput::CAdjFlowOutput(CConfig* config, unsigned short nDim)
    : COutput(config, nDim, false),
      turbModel(config->GetKindTurbModel()),
      contAdj(config->GetContinuousAdjoint()),
      frozenVisc((config->GetFrozenViscDisc() && !contAdj) || (config->GetFrozenViscCont() && contAdj)) {}

// The "AddHistoryOutput(" must not be split over multiple lines to ensure proper python parsing
// clang-format off
void CAdjFlowOutput::AddHistoryOutputFieldsAdjScalarRMSRES(const CConfig* config) {
  if (!frozenVisc) {
    switch (TurbModelFamily(turbModel)) {
      case TurbFamily::SA:
        /// DESCRIPTION: Root-mean square residual of the adjoint nu tilde.
        AddHistoryOutput("RMS_ADJ_NU_TILDE", "rms[A_nu]", ScreenOutputFormat::FIXED, "RMS_RES", "Root-mean square residual of the adjoint nu tilde.", HistoryFieldType::RESIDUAL);
        break;
      case TurbFamily::KW:
        /// DESCRIPTION: Root-mean square residual of the adjoint kinetic energy.
        AddHistoryOutput("RMS_ADJ_TKE", "rms[A_k]", ScreenOutputFormat::FIXED, "RMS_RES", "Root-mean square residual of the adjoint kinetic energy.", HistoryFieldType::RESIDUAL);
        /// DESCRIPTION: Root-mean square residual of the adjoint dissipation.
        AddHistoryOutput("RMS_ADJ_DISSIPATION", "rms[A_w]", ScreenOutputFormat::FIXED, "RMS_RES", "Root-mean square residual of the adjoint dissipation.", HistoryFieldType::RESIDUAL);
        break;
      case TurbFamily::NONE:
        break;
    }
  }

  if (config->GetKindSpeciesModel() == SpeciesModel::SPECIES_TRANSPORT) {
    for (unsigned short iVar = 0; iVar < config->GetnSpecies(); iVar++) {
      AddHistoryOutput("RMS_ADJ_SPECIES_" + config->GetSpeciesLabel(iVar), "rms[A_rho*Y_" + config->GetSpeciesLabel(iVar) + "]", ScreenOutputFormat::FIXED, "RMS_RES", "Root-mean square residual of the adjoint transported species.", HistoryFieldType::RESIDUAL);
    }
  }

  if (config->GetKindSpeciesModel() == SpeciesModel::FLAMELET) {
    const auto& flameletConfigOptions = config->GetFlameletParsedOptions();
    for (auto iCV=0u; iCV < flameletConfigOptions.nControlVars; iCV++) {
      const auto& cvName = flameletConfigOptions.controllingVariableNames[iCV];
      AddHistoryOutput("RMS_ADJ_"+cvName, "rms[" + cvName + "]", ScreenOutputFormat::FIXED, "RMS_RES", "Root-mean square residual of the adjoint " + cvName, HistoryFieldType::RESIDUAL);
    }
    for (unsigned short iScalar = 0; iScalar < flameletConfigOptions.nUserScalars; iScalar++) {
      const auto& scalarName = flameletConfigOptions.userScalarNames[iScalar];
      AddHistoryOutput("RMS_ADJ_" + scalarName, "rms[" + scalarName + "]", ScreenOutputFormat::FIXED, "RMS_RES", "Root-mean square residual of the adjoint of " + scalarName + " .", HistoryFieldType::RESIDUAL);
    }
  }
}

void CAdjFlowOutput::AddHistoryOutputFieldsAdjScalarMAXRES(const CConfig* config) {
  if (!frozenVisc) {
    switch (TurbModelFamily(turbModel)) {
      case TurbFamily::SA:
        /// DESCRIPTION: Maximum residual of the adjoint nu tilde.
        AddHistoryOutput("MAX_ADJ_NU_TILDE", "max[A_nu]", ScreenOutputFormat::FIXED, "MAX_RES", "Maximum residual of the adjoint nu tilde.", HistoryFieldType::RESIDUAL);
        break;
      case TurbFamily::KW:
        /// DESCRIPTION: Maximum residual of the adjoint kinetic energy.
        AddHistoryOutput("MAX_ADJ_TKE", "max[A_k]", ScreenOutputFormat::FIXED, "MAX_RES", "Maximum residual of the adjoint kinetic energy.", HistoryFieldType::RESIDUAL);
        /// DESCRIPTION: Maximum residual of the adjoint dissipation.
        AddHistoryOutput("MAX_ADJ_DISSIPATION", "max[A_w]", ScreenOutputFormat::FIXED, "MAX_RES", "Maximum residual of the adjoint dissipation.", HistoryFieldType::RESIDUAL);
        break;
      case TurbFamily::NONE:
        break;
    }
  }

  if (config->GetKindSpeciesModel() == SpeciesModel::SPECIES_TRANSPORT) {
    for (unsigned short iVar = 0; iVar < config->GetnSpecies(); iVar++) {
      AddHistoryOutput("MAX_ADJ_SPECIES_" + config->GetSpeciesLabel(iVar), "max[A_rho*Y_" + config->GetSpeciesLabel(iVar) + "]",ScreenOutputFormat::FIXED, "MAX_RES", "Maximum residual of the adjoint transported species.", HistoryFieldType::RESIDUAL);
    }
  }

  if (config->GetKindSpeciesModel() == SpeciesModel::FLAMELET) {
    const auto& flameletConfigOptions = config->GetFlameletParsedOptions();
    for (auto iCV=0u; iCV < flameletConfigOptions.nControlVars; iCV++) {
      const auto& cvName = flameletConfigOptions.controllingVariableNames[iCV];
      AddHistoryOutput("MAX_ADJ_" + cvName, "max["+cvName +"]", ScreenOutputFormat::FIXED, "MAX_RES", "Maximum residual of the adjoint " + cvName, HistoryFieldType::RESIDUAL);
    }
    for (unsigned short iScalar = 0; iScalar < flameletConfigOptions.nUserScalars; iScalar++) {
      const auto& scalarName = flameletConfigOptions.userScalarNames[iScalar];
      AddHistoryOutput("MAX_ADJ_" + scalarName, "max[scalar_" + scalarName + "]",ScreenOutputFormat::FIXED, "MAX_RES", "Maximum residual of the adjoint of " + scalarName + " .", HistoryFieldType::RESIDUAL);
    }
  }
}

void CAdjFlowOutput::AddHistoryOutputFieldsAdjScalarBGSRES(const CConfig* config) {
  if (!multiZone) return;

  if (!frozenVisc) {
    switch (TurbModelFamily(turbModel)) {
      case TurbFamily::SA:
        /// DESCRIPTION: BGS residual of the adjoint nu tilde.
        AddHistoryOutput("BGS_ADJ_NU_TILDE", "bgs[A_nu]", ScreenOutputFormat::FIXED, "BGS_RES", "BGS residual of the adjoint nu tilde.", HistoryFieldType::RESIDUAL);
        break;
      case TurbFamily::KW:
        /// DESCRIPTION: BGS residual of the adjoint kinetic energy.
        AddHistoryOutput("BGS_ADJ_TKE", "bgs[A_k]", ScreenOutputFormat::FIXED, "BGS_RES", "BGS residual of the adjoint kinetic energy.", HistoryFieldType::RESIDUAL);
        /// DESCRIPTION: BGS residual of the adjoint dissipation.
        AddHistoryOutput("BGS_ADJ_DISSIPATION", "bgs[A_w]", ScreenOutputFormat::FIXED, "BGS_RES", "BGS residual of the adjoint dissipation.", HistoryFieldType::RESIDUAL);
        break;
      case TurbFamily::NONE:
        break;
    }
  }

  if (config->GetKindSpeciesModel() == SpeciesModel::SPECIES_TRANSPORT) {
    for (unsigned short iVar = 0; iVar < config->GetnSpecies(); iVar++) {
      AddHistoryOutput("BGS_ADJ_SPECIES_" + std::to_string(iVar), "bgs[A_rho*Y_" + std::to_string(iVar) + "]", ScreenOutputFormat::FIXED, "BGS_RES", "BGS residual of the adjoint transported species.", HistoryFieldType::RESIDUAL);
    }
  }

  if (config->GetKindSpeciesModel() == SpeciesModel::FLAMELET) {
    const auto& flameletConfigOptions = config->GetFlameletParsedOptions();
    for (auto iCV=0u; iCV < flameletConfigOptions.nControlVars; iCV++) {
      const auto& cvName = flameletConfigOptions.controllingVariableNames[iCV];
      AddHistoryOutput("BGS_ADJ_" + cvName, "bgs[" + cvName + "]", ScreenOutputFormat::FIXED, "BGS_RES", "BGS residual of the adjoint " + cvName, HistoryFieldType::RESIDUAL);
    }

    for (unsigned short iScalar = 0; iScalar < flameletConfigOptions.nUserScalars; iScalar++) {
      const auto& scalarName = flameletConfigOptions.userScalarNames[iScalar];
      AddHistoryOutput("BGS_ADJ_" + scalarName, "bgs[" + scalarName + "]", ScreenOutputFormat::FIXED, "BGS_RES", "BGS residual of the adjoint of " + scalarName + " .", HistoryFieldType::RESIDUAL);
    }
  }
}

void CAdjFlowOutput::AddHistoryOutputFieldsAdjScalarLinsol(const CConfig* config) {
  if ((turbModel != TurbModel::NONE) && !frozenVisc) {
    AddHistoryOutput("LINSOL_ITER_TURB", "LinSolIterTurb", ScreenOutputFormat::INTEGER, "LINSOL", "Number of iterations of the linear solver for turbulence.");
    AddHistoryOutput("LINSOL_RESIDUAL_TURB", "LinSolResTurb", ScreenOutputFormat::FIXED, "LINSOL", "Residual of the linear solver for turbulence.");
  }

  if (config->GetKindSpeciesModel() == SpeciesModel::SPECIES_TRANSPORT) {
    AddHistoryOutput("LINSOL_ITER_SPECIES", "LinSolIterSpecies", ScreenOutputFormat::INTEGER, "LINSOL", "Number of iterations of the linear solver for species solver.");
    AddHistoryOutput("LINSOL_RESIDUAL_SPECIES", "LinSolResSpecies", ScreenOutputFormat::FIXED, "LINSOL", "Residual of the linear solver for species solver.");
  }

  if (config->GetKindSpeciesModel() == SpeciesModel::FLAMELET) {
    AddHistoryOutput("LINSOL_ITER_FLAMELET", "LinSolIterScalar", ScreenOutputFormat::INTEGER, "LINSOL", "Number of iterations of the linear solver for scalar solver.");
    AddHistoryOutput("LINSOL_RESIDUAL_FLAMELET", "LinSolResScalar", ScreenOutputFormat::FIXED, "LINSOL", "Residual of the linear solver for scalar solver.");
  }
}
// clang-format on

void CAdjFlowOutput::LoadHistoryDataAdjScalar(const CConfig* config, const CSolver* const* solver) {
  const auto adjturbSolver = solver[ADJTURB_SOL];
  const auto adjspeciesSolver = solver[ADJSPECIES_SOL];

  if (!frozenVisc) {
    switch (TurbModelFamily(turbModel)) {
      case TurbFamily::SA:
        SetHistoryOutputValue("RMS_ADJ_NU_TILDE", log10(adjturbSolver->GetResRMS(0)));
        SetHistoryOutputValue("MAX_ADJ_NU_TILDE", log10(adjturbSolver->GetResMax(0)));
        if (multiZone) {
          SetHistoryOutputValue("BGS_ADJ_NU_TILDE", log10(adjturbSolver->GetResBGS(0)));
        }
        break;
      case TurbFamily::KW:
        SetHistoryOutputValue("RMS_ADJ_TKE", log10(adjturbSolver->GetResRMS(0)));
        SetHistoryOutputValue("RMS_ADJ_DISSIPATION", log10(adjturbSolver->GetResRMS(1)));
        SetHistoryOutputValue("MAX_ADJ_TKE", log10(adjturbSolver->GetResMax(0)));
        SetHistoryOutputValue("MAX_ADJ_DISSIPATION", log10(adjturbSolver->GetResMax(1)));
        if (multiZone) {
          SetHistoryOutputValue("BGS_ADJ_TKE", log10(adjturbSolver->GetResBGS(0)));
          SetHistoryOutputValue("BGS_ADJ_DISSIPATION", log10(adjturbSolver->GetResBGS(1)));
        }
        break;
      case TurbFamily::NONE:
        break;
    }

    if (turbModel != TurbModel::NONE) {
      SetHistoryOutputValue("LINSOL_ITER_TURB", adjturbSolver->GetIterLinSolver());
      SetHistoryOutputValue("LINSOL_RESIDUAL_TURB", log10(adjturbSolver->GetResLinSolver()));
    }
  }

  if (config->GetKindSpeciesModel() == SpeciesModel::SPECIES_TRANSPORT) {
    for (unsigned short iVar = 0; iVar < config->GetnSpecies(); iVar++) {
      SetHistoryOutputValue("RMS_ADJ_SPECIES_" + config->GetSpeciesLabel(iVar),
                            log10(adjspeciesSolver->GetResRMS(iVar)));
      SetHistoryOutputValue("MAX_ADJ_SPECIES_" + config->GetSpeciesLabel(iVar),
                            log10(adjspeciesSolver->GetResMax(iVar)));
      if (multiZone) {
        SetHistoryOutputValue("BGS_ADJ_SPECIES_" + config->GetSpeciesLabel(iVar),
                              log10(adjspeciesSolver->GetResBGS(iVar)));
      }
    }

    SetHistoryOutputValue("LINSOL_ITER_SPECIES", adjspeciesSolver->GetIterLinSolver());
    SetHistoryOutputValue("LINSOL_RESIDUAL_SPECIES", log10(adjspeciesSolver->GetResLinSolver()));
  }

  if (config->GetKindSpeciesModel() == SpeciesModel::FLAMELET) {
    const auto& flameletConfigOptions = config->GetFlameletParsedOptions();
    for (auto iCV = 0u; iCV < flameletConfigOptions.nControlVars; iCV++) {
      const auto& cvName = flameletConfigOptions.controllingVariableNames[iCV];
      SetHistoryOutputValue("RMS_ADJ_" + cvName, log10(adjspeciesSolver->GetResRMS(iCV)));
      SetHistoryOutputValue("MAX_ADJ_" + cvName, log10(adjspeciesSolver->GetResMax(iCV)));
      if (multiZone) SetHistoryOutputValue("BGS_ADJ_" + cvName, log10(adjspeciesSolver->GetResBGS(iCV)));
    }

    for (unsigned short iScalar = 0; iScalar < flameletConfigOptions.nUserScalars; iScalar++) {
      const auto& scalarName = flameletConfigOptions.userScalarNames[iScalar];
      SetHistoryOutputValue("RMS_ADJ_" + scalarName, log10(adjspeciesSolver->GetResRMS(2 + iScalar)));
      SetHistoryOutputValue("MAX_ADJ_" + scalarName, log10(adjspeciesSolver->GetResMax(2 + iScalar)));
      if (multiZone) {
        SetHistoryOutputValue("BGS_ADJ_" + scalarName, log10(adjspeciesSolver->GetResBGS(2 + iScalar)));
      }
    }

    SetHistoryOutputValue("LINSOL_ITER_FLAMELET", adjspeciesSolver->GetIterLinSolver());
    SetHistoryOutputValue("LINSOL_RESIDUAL_FLAMELET", log10(adjspeciesSolver->GetResLinSolver()));
  }

  ComputeSimpleCustomOutputs(config);
}

void CAdjFlowOutput::SetVolumeOutputFieldsAdjScalarSolution(const CConfig* config) {
  if (!frozenVisc) {
    switch (TurbModelFamily(turbModel)) {
      case TurbFamily::SA:
        /// DESCRIPTION: Adjoint nu tilde.
        AddVolumeOutput("ADJ_NU_TILDE", "Adjoint_Nu_Tilde", "SOLUTION", "Adjoint Spalart-Allmaras variable");
        break;
      case TurbFamily::KW:
        /// DESCRIPTION: Adjoint kinetic energy.
        AddVolumeOutput("ADJ_TKE", "Adjoint_TKE", "SOLUTION", "Adjoint turbulent kinetic energy");
        /// DESCRIPTION: Adjoint dissipation.
        AddVolumeOutput("ADJ_DISSIPATION", "Adjoint_Omega", "SOLUTION", "Adjoint rate of dissipation");
        break;
      case TurbFamily::NONE:
        break;
    }
  }

  if (config->GetKindSpeciesModel() == SpeciesModel::SPECIES_TRANSPORT) {
    for (unsigned short iVar = 0; iVar < config->GetnSpecies(); iVar++) {
      AddVolumeOutput("ADJ_SPECIES_" + std::to_string(iVar), "Adjoint_Species_" + std::to_string(iVar), "SOLUTION",
                      "Adjoint Species variable");
    }
  }

  if (config->GetKindSpeciesModel() == SpeciesModel::FLAMELET) {
    const auto& flameletConfigOptions = config->GetFlameletParsedOptions();
    for (auto iCV = 0u; iCV < flameletConfigOptions.nControlVars; iCV++) {
      const auto& cvName = flameletConfigOptions.controllingVariableNames[iCV];
      AddVolumeOutput("ADJ_" + cvName, "Adjoint_" + cvName, "SOLUTION",
                      "Adjoint of the " + cvName + " controlling variable.");
    }

    for (unsigned short iScalar = 0; iScalar < flameletConfigOptions.nUserScalars; iScalar++) {
      const auto& scalarName = flameletConfigOptions.userScalarNames[iScalar];
      AddVolumeOutput("ADJ_" + scalarName, "Adjoint_" + scalarName, "SOLUTION", "Adjoint of " + scalarName);
    }
  }
}

void CAdjFlowOutput::SetVolumeOutputFieldsAdjScalarResidual(const CConfig* config) {
  if (!frozenVisc) {
    switch (TurbModelFamily(turbModel)) {
      case TurbFamily::SA:
        /// DESCRIPTION: Residual of the nu tilde.
        AddVolumeOutput("RES_ADJ_NU_TILDE", "Residual_Adjoint_Nu_Tilde", "RESIDUAL",
                        "Residual of the adjoint Spalart-Allmaras variable");
        break;
      case TurbFamily::KW:
        /// DESCRIPTION: Residual of the adjoint kinetic energy.
        AddVolumeOutput("RES_ADJ_TKE", "Residual_Adjoint_TKE", "RESIDUAL",
                        "Residual of the adjoint turb. kinetic energy");
        /// DESCRIPTION: Residual of the adjoint dissipation.
        AddVolumeOutput("RES_ADJ_DISSIPATION", "Residual_Adjoint_Omega", "RESIDUAL",
                        "Residual of adjoint rate of dissipation");
        break;
      case TurbFamily::NONE:
        break;
    }
  }

  if (config->GetKindSpeciesModel() == SpeciesModel::SPECIES_TRANSPORT) {
    for (unsigned short iVar = 0; iVar < config->GetnSpecies(); iVar++) {
      AddVolumeOutput("RES_ADJ_SPECIES_" + std::to_string(iVar), "Residual_Adjoint_Species_" + std::to_string(iVar),
                      "RESIDUAL", "Residual of the adjoint Species variable");
    }
  }

  if (config->GetKindSpeciesModel() == SpeciesModel::FLAMELET) {
    const auto& flameletConfigOptions = config->GetFlameletParsedOptions();
    for (auto iCV = 0u; iCV < flameletConfigOptions.nControlVars; iCV++) {
      const auto& cvName = flameletConfigOptions.controllingVariableNames[iCV];
      AddVolumeOutput("RES_ADJ_" + cvName, "Residual_Adjoint_" + cvName, "RESIDUAL",
                      "Residual of the adjoint of " + cvName);
    }
    for (unsigned short iScalar = 0; iScalar < flameletConfigOptions.nUserScalars; iScalar++) {
      const auto& scalarName = flameletConfigOptions.userScalarNames[iScalar];
      AddVolumeOutput("RES_ADJ_" + scalarName, "Residual_Adjoint_" + scalarName, "RESIDUAL",
                      "Residual of the adjoint of " + scalarName);
    }
  }
}

void CAdjFlowOutput::LoadVolumeDataAdjScalar(const CConfig* config, const CSolver* const* solver,
                                             const unsigned long iPoint) {
  const auto nodeAdjTurb = ((turbModel != TurbModel::NONE) && !frozenVisc) ? solver[ADJTURB_SOL]->GetNodes() : nullptr;
  const auto nodeAdjSpecies =
      (config->GetKindSpeciesModel() != SpeciesModel::NONE) ? solver[ADJSPECIES_SOL]->GetNodes() : nullptr;

  if (!frozenVisc) {
    switch (TurbModelFamily(turbModel)) {
      case TurbFamily::SA:
        SetVolumeOutputValue("ADJ_NU_TILDE", iPoint, nodeAdjTurb->GetSolution(iPoint, 0));
        SetVolumeOutputValue("RES_ADJ_NU_TILDE", iPoint,
                             nodeAdjTurb->GetSolution(iPoint, 0) - nodeAdjTurb->GetSolutionOld(iPoint, 0));
        break;
      case TurbFamily::KW:
        SetVolumeOutputValue("ADJ_TKE", iPoint, nodeAdjTurb->GetSolution(iPoint, 0));
        SetVolumeOutputValue("ADJ_DISSIPATION", iPoint, nodeAdjTurb->GetSolution(iPoint, 1));
        SetVolumeOutputValue("RES_ADJ_TKE", iPoint,
                             nodeAdjTurb->GetSolution(iPoint, 0) - nodeAdjTurb->GetSolutionOld(iPoint, 0));
        SetVolumeOutputValue("RES_ADJ_DISSIPATION", iPoint,
                             nodeAdjTurb->GetSolution(iPoint, 1) - nodeAdjTurb->GetSolutionOld(iPoint, 1));
        break;
      case TurbFamily::NONE:
        break;
    }
  }

  if (config->GetKindSpeciesModel() == SpeciesModel::SPECIES_TRANSPORT) {
    for (unsigned short iVar = 0; iVar < config->GetnSpecies(); iVar++) {
      SetVolumeOutputValue("ADJ_SPECIES_" + std::to_string(iVar), iPoint, nodeAdjSpecies->GetSolution(iPoint, iVar));
      SetVolumeOutputValue("RES_ADJ_SPECIES_" + std::to_string(iVar), iPoint,
                           nodeAdjSpecies->GetSolution(iPoint, iVar) - nodeAdjSpecies->GetSolutionOld(iPoint, iVar));
    }
  }

  if (config->GetKindSpeciesModel() == SpeciesModel::FLAMELET) {
    const auto& flameletConfigOptions = config->GetFlameletParsedOptions();
    for (auto iCV = 0u; iCV < flameletConfigOptions.nControlVars; iCV++) {
      const auto& cvName = flameletConfigOptions.controllingVariableNames[iCV];
      SetVolumeOutputValue("ADJ_" + cvName, iPoint, nodeAdjSpecies->GetSolution(iPoint, iCV));
      SetVolumeOutputValue("RES_ADJ_" + cvName, iPoint,
                           nodeAdjSpecies->GetSolution(iPoint, iCV) - nodeAdjSpecies->GetSolutionOld(iPoint, iCV));
    }
    for (unsigned short iScalar = 0; iScalar < flameletConfigOptions.nUserScalars; iScalar++) {
      const auto& scalarName = flameletConfigOptions.userScalarNames[iScalar];
      SetVolumeOutputValue("ADJ_" + scalarName, iPoint,
                           nodeAdjSpecies->GetSolution(iPoint, flameletConfigOptions.nControlVars + iScalar));
      SetVolumeOutputValue("RES_ADJ_" + scalarName, iPoint,
                           nodeAdjSpecies->GetSolution(iPoint, flameletConfigOptions.nControlVars + iScalar) -
                               nodeAdjSpecies->GetSolutionOld(iPoint, flameletConfigOptions.nControlVars + iScalar));
    }
  }
}
