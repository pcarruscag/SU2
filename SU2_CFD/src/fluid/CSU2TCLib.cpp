/*!
 * \file CSU2TCLib.cpp
 * \brief Source of user defined 2T nonequilibrium gas model.
 * \author C. Garbacz, W. Maier, S. R. Copeland, J. Needels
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

#include "../../include/fluid/CSU2TCLib.hpp"
#include "../../../Common/include/option_structure.hpp"

#include <iomanip>
#include <sstream>

/*--- Freestream mass fractions are supplied by the user as decimal literals and
      accumulated in double precision, so a physically exact composition need not
      sum to bit-exact unity (e.g. 0.999 + 4*0.00025 sums to 1 - 1.1e-16). Compare
      against a roundoff tolerance instead: tight enough that any real typo is
      still rejected, loose enough that valid input never is. ---*/
constexpr passivedouble MASSFRAC_SUM_TOL = 1.0E-10;

/*--- Report the offending sum with enough digits to tell it apart from unity;
      the default six decimals of to_string would print 1.000000 for a sum that
      fails the tolerance by less than 5e-7. ---*/
static string MassFracSumErrorMessage(su2double mf) {
  ostringstream msg;
  msg << "CONFIG ERROR: Initial gas mass fractions do not sum to 1 (sum = " << setprecision(16)
      << SU2_TYPE::GetValue(mf) << ")";
  return msg.str();
}

CSU2TCLib::CSU2TCLib(const CConfig* config, unsigned short valNDim, bool viscous) : CNEMOGas(config, valNDim) {
  unsigned short maxEl = 0;
  su2double mf = 0.0;

  const auto massFracFreestream = config->GetGasComposition();

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) mf += massFracFreestream[iSpecies];

  /*--- Allocate vectors for gas properties ---*/
  nElStates.resize(nSpecies, 0);
  charVibTemp.resize(nSpecies, 0.0);
  rotationModes.resize(nSpecies, 0.0);
  diss.resize(nSpecies, 0.0);
  a.resize(5, 0.0);
  omega11.resize(nSpecies, nSpecies, 4, 0.0);
  omega22.resize(nSpecies, nSpecies, 4, 0.0);
  rxnConstantTable.resize(6, 5) = su2double(0.0);
  catRecombTable.resize(nSpecies, 2) = 0;
  blottner.resize(nSpecies, 3) = su2double(0.0);
  taus.resize(nSpecies, 0.0);
  eveEq.resize(nSpecies, 0.0);
  eve.resize(nSpecies, 0.0);

  if (viscous) {
    molarFracWBE.resize(nSpecies, 0.0);
    phis.resize(nSpecies, 0.0);
    mus.resize(nSpecies, 0.0);
  }

  if (gasModel == "ARGON") {
    if (nSpecies != 1) {
      SU2_MPI::Error("CONFIG ERROR: nSpecies mismatch between gas model & gas composition", CURRENT_FUNCTION);
    }
    mf = 0.0;
    for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) mf += massFracFreestream[iSpecies];
    if (fabs(mf - 1.0) > MASSFRAC_SUM_TOL) {
      SU2_MPI::Error(MassFracSumErrorMessage(mf), CURRENT_FUNCTION);
    }

    /*--- Define parameters of the gas model ---*/
    gamma = 1.667;
    nReactions = 0;

    // Molar mass [kg/kmol]
    molarMass[0] = 39.948;
    // Rotational modes of energy storage
    rotationModes[0] = 0.0;
    // Characteristic vibrational temperatures
    charVibTemp[0] = 0.0;

    enthalpyFormation[0] = 0.0;
    refTemperature[0] = 0.0;
    nElStates[0] = 7;

    for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) maxEl = max(maxEl, nElStates[iSpecies]);

    /*--- Allocate and initialize electron data arrays ---*/
    charElTemp.resize(nSpecies, maxEl) = su2double(0.0);
    elDegeneracy.resize(nSpecies, maxEl) = su2double(0.0);

    /*--- AR: Blottner coefficients. ---*/
    blottner(0, 0) = 3.83444322E-03;
    blottner(0, 1) = 6.74718764E-01;
    blottner(0, 2) = -1.24290388E+01;

    /*--- AR: 7 states ---*/
    charElTemp(0, 0) = 0.000000000000000E+00;
    charElTemp(0, 1) = 1.611135736988230E+05;
    charElTemp(0, 2) = 1.625833076870950E+05;
    charElTemp(0, 3) = 1.636126382960720E+05;
    charElTemp(0, 4) = 1.642329518358000E+05;
    charElTemp(0, 5) = 1.649426852542080E+05;
    charElTemp(0, 6) = 1.653517702884570E+05;
    elDegeneracy(0, 0) = 1;
    elDegeneracy(0, 1) = 9;
    elDegeneracy(0, 2) = 21;
    elDegeneracy(0, 3) = 7;
    elDegeneracy(0, 4) = 3;
    elDegeneracy(0, 5) = 5;
    elDegeneracy(0, 6) = 15;

    /*--- Catalytic wall table ---*/
    // Creation/Destruction (+1/-1), Index of monoatomic reactants.
    // Argon not used.
    catRecombTable(0, 0) = 0;
    catRecombTable(0, 1) = 0;

    /*--- Values used in the Sutherland's formula. ---*/
    if (viscous) {
      // F.M. White, Viscous Fluid Flow, 3rd ed., McGraw-Hill, 2006.
      muRef[0] = 2.125E-5;
      kRef[0] = 0.0163;
      smRef[0] = 114.0;
      skRef[0] = 170;
    }

  } else if (gasModel == "N2") {
    /*--- Check for errors in the initialization ---*/
    if (nSpecies != 2) {
      SU2_MPI::Error("CONFIG ERROR: nSpecies mismatch between gas model & gas composition", CURRENT_FUNCTION);
    }
    mf = 0.0;
    for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) mf += massFracFreestream[iSpecies];
    if (fabs(mf - 1.0) > MASSFRAC_SUM_TOL) {
      SU2_MPI::Error(MassFracSumErrorMessage(mf), CURRENT_FUNCTION);
    }

    /*--- Define parameters of the gas model ---*/
    gamma = 1.4;
    nReactions = 2;

    reactions.resize(nReactions, 2, 6, 0.0);
    arrheniusCoefficient.resize(nReactions, 0.0);
    arrheniusEta.resize(nReactions, 0.0);
    arrheniusTheta.resize(nReactions, 0.0);
    tcfA.resize(nReactions, 0.0);
    tcfB.resize(nReactions, 0.0);
    tcbA.resize(nReactions, 0.0);
    tcbB.resize(nReactions, 0.0);

    /*--- Assign gas properties ---*/
    // Rotational modes of energy storage
    rotationModes[0] = 2.0;
    rotationModes[1] = 0.0;
    // Molar mass [kg/kmol]
    molarMass[0] = 2.0 * 14.0067;
    molarMass[1] = 14.0067;
    // Characteristic vibrational temperatures
    charVibTemp[0] = 3395.0;
    charVibTemp[1] = 0.0;
    // Formation enthalpy: (JANAF values [KJ/Kmol])
    // J/kg - from Scalabrin
    enthalpyFormation[0] = 0.0;     // N2
    enthalpyFormation[1] = 3.36E7;  // N
    // Reference temperature (JANAF values, [K])
    refTemperature[0] = 0.0;
    refTemperature[1] = 0.0;
    // Blottner viscosity coefficients
    // A                       // B                       // C
    blottner(0, 0) = 2.68E-2;
    blottner(0, 1) = 3.18E-1;
    blottner(0, 2) = -1.13E1;  // N2
    blottner(1, 0) = 1.16E-2;
    blottner(1, 1) = 6.03E-1;
    blottner(1, 2) = -1.24E1;  // N
    // Number of electron states
    nElStates[0] = 15;  // N2
    nElStates[1] = 3;   // N
    for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) maxEl = max(maxEl, nElStates[iSpecies]);

    /*--- Allocate and initialize electron data arrays ---*/
    charElTemp.resize(nSpecies, maxEl) = su2double(0.0);
    elDegeneracy.resize(nSpecies, maxEl) = su2double(0.0);

    /*--- Assign values to data structures ---*/
    // N2: 15 states
    charElTemp(0, 0) = 0.000000000000000E+00;
    charElTemp(0, 1) = 7.223156514095200E+04;
    charElTemp(0, 2) = 8.577862640384000E+04;
    charElTemp(0, 3) = 8.605026716160000E+04;
    charElTemp(0, 4) = 9.535118627874400E+04;
    charElTemp(0, 5) = 9.805635702203200E+04;
    charElTemp(0, 6) = 9.968267656935200E+04;
    charElTemp(0, 7) = 1.048976467715200E+05;
    charElTemp(0, 8) = 1.116489555200000E+05;
    charElTemp(0, 9) = 1.225836470400000E+05;
    charElTemp(0, 10) = 1.248856873600000E+05;
    charElTemp(0, 11) = 1.282476158188320E+05;
    charElTemp(0, 12) = 1.338060936000000E+05;
    charElTemp(0, 13) = 1.404296391107200E+05;
    charElTemp(0, 14) = 1.504958859200000E+05;
    elDegeneracy(0, 0) = 1;
    elDegeneracy(0, 1) = 3;
    elDegeneracy(0, 2) = 6;
    elDegeneracy(0, 3) = 6;
    elDegeneracy(0, 4) = 3;
    elDegeneracy(0, 5) = 1;
    elDegeneracy(0, 6) = 2;
    elDegeneracy(0, 7) = 2;
    elDegeneracy(0, 8) = 5;
    elDegeneracy(0, 9) = 1;
    elDegeneracy(0, 10) = 6;
    elDegeneracy(0, 11) = 6;
    elDegeneracy(0, 12) = 10;
    elDegeneracy(0, 13) = 6;
    elDegeneracy(0, 14) = 6;
    // N: 3 states
    charElTemp(1, 0) = 0.000000000000000E+00;
    charElTemp(1, 1) = 2.766469645581980E+04;
    charElTemp(1, 2) = 4.149309313560210E+04;
    elDegeneracy(1, 0) = 4;
    elDegeneracy(1, 1) = 10;
    elDegeneracy(1, 2) = 6;
    /*--- Set Arrhenius coefficients for chemical reactions ---*/
    // Note: Data lists coefficients in (cm^3/mol-s) units, need to convert
    //       to (m^3/kmol-s) to be consistent with the rest of the code
    // Pre-exponential factor
    arrheniusCoefficient[0] = 7.0E21;
    arrheniusCoefficient[1] = 3.0E22;
    // Rate-controlling temperature exponent
    arrheniusEta[0] = -1.60;
    arrheniusEta[1] = -1.60;
    // Characteristic temperature
    arrheniusTheta[0] = 113200.0;
    arrheniusTheta[1] = 113200.0;
    /*--- Set reaction maps ---*/
    // N2 + N2 -> 2N + N2
    reactions(0, 0, 0) = 0;
    reactions(0, 0, 1) = 0;
    reactions(0, 0, 2) = nSpecies;
    reactions(0, 1, 0) = 1;
    reactions(0, 1, 1) = 1;
    reactions(0, 1, 2) = 0;
    // N2 + N -> 2N + N
    reactions(1, 0, 0) = 0;
    reactions(1, 0, 1) = 1;
    reactions(1, 0, 2) = nSpecies;
    reactions(1, 1, 0) = 1;
    reactions(1, 1, 1) = 1;
    reactions(1, 1, 2) = 1;
    /*--- Set rate-controlling temperature exponents ---*/
    //  -----------  Tc = Ttr^a * Tve^b  -----------
    //
    // Forward Reactions
    //   Dissociation:      a = 0.5, b = 0.5  (OR a = 0.7, b =0.3)
    //   Exchange:          a = 1,   b = 0
    //   Impact ionization: a = 0,   b = 1
    //
    // Backward Reactions
    //   Recomb ionization:      a = 0, b = 1
    //   Impact ionization:      a = 0, b = 1
    //   N2 impact dissociation: a = 0, b = 1
    //   Others:                 a = 1, b = 0
    tcfA[0] = 0.5;
    tcfB[0] = 0.5;
    tcbA[0] = 1;
    tcbB[0] = 0;
    tcfA[1] = 0.5;
    tcfB[1] = 0.5;
    tcbA[1] = 1;
    tcbB[1] = 0;

    /*--- Dissociation potential [KJ/kg] ---*/
    diss[0] = 3.36E4;
    diss[1] = 0.0;

    /*--- Collision integral data ---*/
    // Index 1: collider
    // Index 2: partner
    // Index 3: A1, A2, A3
    omega11(0, 0, 0) = -6.0614558E-03;
    omega11(0, 0, 1) = 1.2689102E-01;
    omega11(0, 0, 2) = -1.0616948E+00;
    omega11(0, 0, 3) = 8.0955466E+02;
    omega11(0, 1, 0) = -1.0796249E-02;
    omega11(0, 1, 1) = 2.2656509E-01;
    omega11(0, 1, 2) = -1.7910602E+00;
    omega11(0, 1, 3) = 4.0455218E+03;
    omega11(1, 0, 0) = -1.0796249E-02;
    omega11(1, 0, 1) = 2.2656509E-01;
    omega11(1, 0, 2) = -1.7910602E+00;
    omega11(1, 0, 3) = 4.0455218E+03;
    omega11(1, 1, 0) = -9.6083779E-03;
    omega11(1, 1, 1) = 2.0938971E-01;
    omega11(1, 1, 2) = -1.7386904E+00;
    omega11(1, 1, 3) = 3.3587983E+03;
    omega22(0, 0, 0) = -7.6303990E-03;
    omega22(0, 0, 1) = 1.6878089E-01;
    omega22(0, 0, 2) = -1.4004234E+00;
    omega22(0, 0, 3) = 2.1427708E+03;
    omega22(0, 1, 0) = -8.3493693E-03;
    omega22(0, 1, 1) = 1.7808911E-01;
    omega22(0, 1, 2) = -1.4466155E+00;
    omega22(0, 1, 3) = 1.9324210E+03;
    omega22(1, 0, 0) = -8.3493693E-03;
    omega22(1, 0, 1) = 1.7808911E-01;
    omega22(1, 0, 2) = -1.4466155E+00;
    omega22(1, 0, 3) = 1.9324210E+03;
    omega22(1, 1, 0) = -7.7439615E-03;
    omega22(1, 1, 1) = 1.7129007E-01;
    omega22(1, 1, 2) = -1.4809088E+00;
    omega22(1, 1, 3) = 2.1284951E+03;

    /*--- Catalytic wall table ---*/
    // Creation/Destruction (+1/-1), Index of monoatomic reactants.
    // Monoatomic species (N,O) recombine into diaatomic (N2, O2)
    catRecombTable(0, 0) = 1;
    catRecombTable(0, 1) = 1;
    catRecombTable(1, 0) = -1;
    catRecombTable(1, 1) = 1;

    /*--- Values used in the Sutherland's formula. ---*/
    if (viscous) {
      // F.M. White, Viscous Fluid Flow, 3rd ed., McGraw-Hill, 2006.
      kRef[0] = 0.0242;
      muRef[0] = 1.663E-5;
      smRef[0] = 107.0;
      skRef[0] = 150.0;
    }

  } else if (gasModel == "AIR-5") {
    /*--- Check for errors in the initialization ---*/
    if (nSpecies != 5) {
      SU2_MPI::Error("CONFIG ERROR: nSpecies mismatch between gas model & gas composition", CURRENT_FUNCTION);
    }
    mf = 0.0;
    for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) mf += massFracFreestream[iSpecies];
    if (fabs(mf - 1.0) > MASSFRAC_SUM_TOL) {
      SU2_MPI::Error(MassFracSumErrorMessage(mf), CURRENT_FUNCTION);
    }

    /*--- Define parameters of the gas model ---*/
    gamma = 1.4;
    nReactions = 17;

    reactions.resize(nReactions, 2, 6, 0.0);
    arrheniusCoefficient.resize(nReactions, 0.0);
    arrheniusEta.resize(nReactions, 0.0);
    arrheniusTheta.resize(nReactions, 0.0);
    tcfA.resize(nReactions, 0.0);
    tcfB.resize(nReactions, 0.0);
    tcbA.resize(nReactions, 0.0);
    tcbB.resize(nReactions, 0.0);

    /*--- Assign gas properties ---*/
    // Rotational modes of energy storage
    rotationModes[0] = 2.0;
    rotationModes[1] = 2.0;
    rotationModes[2] = 2.0;
    rotationModes[3] = 0.0;
    rotationModes[4] = 0.0;
    // Molar mass [kg/kmol]
    molarMass[0] = 2.0 * 14.0067;
    molarMass[1] = 2.0 * 15.9994;
    molarMass[2] = 14.0067 + 15.9994;
    molarMass[3] = 14.0067;
    molarMass[4] = 15.9994;
    // Characteristic vibrational temperatures
    charVibTemp[0] = 3395.0;
    charVibTemp[1] = 2239.0;
    charVibTemp[2] = 2817.0;
    charVibTemp[3] = 0.0;
    charVibTemp[4] = 0.0;
    // Formation enthalpy: (Scalabrin values, J/kg)
    enthalpyFormation[0] = 0.0;     // N2
    enthalpyFormation[1] = 0.0;     // O2
    enthalpyFormation[2] = 3.0E6;   // NO
    enthalpyFormation[3] = 3.36E7;  // N
    enthalpyFormation[4] = 1.54E7;  // O
    // Reference temperature (JANAF values, [K])
    refTemperature[0] = 0.0;
    refTemperature[1] = 0.0;
    refTemperature[2] = 0.0;
    refTemperature[3] = 0.0;
    refTemperature[4] = 0.0;
    // Blottner viscosity coefficients
    // A                        // B                        // C
    blottner(0, 0) = 2.68E-2;
    blottner(0, 1) = 3.18E-1;
    blottner(0, 2) = -1.13E1;  // N2
    blottner(1, 0) = 4.49E-2;
    blottner(1, 1) = -8.26E-2;
    blottner(1, 2) = -9.20E0;  // O2
    blottner(2, 0) = 4.36E-2;
    blottner(2, 1) = -3.36E-2;
    blottner(2, 2) = -9.58E0;  // NO
    blottner(3, 0) = 1.16E-2;
    blottner(3, 1) = 6.03E-1;
    blottner(3, 2) = -1.24E1;  // N
    blottner(4, 0) = 2.03E-2;
    blottner(4, 1) = 4.29E-1;
    blottner(4, 2) = -1.16E1;  // O
    // Number of electron states
    nElStates[0] = 15;  // N2
    nElStates[1] = 7;   // O2
    nElStates[2] = 16;  // NO
    nElStates[3] = 3;   // N
    nElStates[4] = 5;   // O
    for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) maxEl = max(maxEl, nElStates[iSpecies]);
    /*--- Allocate and initialize electron data arrays ---*/
    charElTemp.resize(nSpecies, maxEl) = su2double(0.0);
    elDegeneracy.resize(nSpecies, maxEl) = su2double(0.0);

    // N2: 15 states
    charElTemp(0, 0) = 0.000000000000000E+00;
    charElTemp(0, 1) = 7.223156514095200E+04;
    charElTemp(0, 2) = 8.577862640384000E+04;
    charElTemp(0, 3) = 8.605026716160000E+04;
    charElTemp(0, 4) = 9.535118627874400E+04;
    charElTemp(0, 5) = 9.805635702203200E+04;
    charElTemp(0, 6) = 9.968267656935200E+04;
    charElTemp(0, 7) = 1.048976467715200E+05;
    charElTemp(0, 8) = 1.116489555200000E+05;
    charElTemp(0, 9) = 1.225836470400000E+05;
    charElTemp(0, 10) = 1.248856873600000E+05;
    charElTemp(0, 11) = 1.282476158188320E+05;
    charElTemp(0, 12) = 1.338060936000000E+05;
    charElTemp(0, 13) = 1.404296391107200E+05;
    charElTemp(0, 14) = 1.504958859200000E+05;
    elDegeneracy(0, 0) = 1;
    elDegeneracy(0, 1) = 3;
    elDegeneracy(0, 2) = 6;
    elDegeneracy(0, 3) = 6;
    elDegeneracy(0, 4) = 3;
    elDegeneracy(0, 5) = 1;
    elDegeneracy(0, 6) = 2;
    elDegeneracy(0, 7) = 2;
    elDegeneracy(0, 8) = 5;
    elDegeneracy(0, 9) = 1;
    elDegeneracy(0, 10) = 6;
    elDegeneracy(0, 11) = 6;
    elDegeneracy(0, 12) = 10;
    elDegeneracy(0, 13) = 6;
    elDegeneracy(0, 14) = 6;
    // O2: 7 states
    charElTemp(1, 0) = 0.000000000000000E+00;
    charElTemp(1, 1) = 1.139156019700800E+04;
    charElTemp(1, 2) = 1.898473947826400E+04;
    charElTemp(1, 3) = 4.755973576639200E+04;
    charElTemp(1, 4) = 4.991242097343200E+04;
    charElTemp(1, 5) = 5.092268575561600E+04;
    charElTemp(1, 6) = 7.189863255967200E+04;
    elDegeneracy(1, 0) = 3;
    elDegeneracy(1, 1) = 2;
    elDegeneracy(1, 2) = 1;
    elDegeneracy(1, 3) = 1;
    elDegeneracy(1, 4) = 6;
    elDegeneracy(1, 5) = 3;
    elDegeneracy(1, 6) = 3;
    // NO: 16 states
    charElTemp(2, 0) = 0.000000000000000E+00;
    charElTemp(2, 1) = 5.467345760000000E+04;
    charElTemp(2, 2) = 6.317139627802400E+04;
    charElTemp(2, 3) = 6.599450342445600E+04;
    charElTemp(2, 4) = 6.906120960000000E+04;
    charElTemp(2, 5) = 7.049998480000000E+04;
    charElTemp(2, 6) = 7.491055017560000E+04;
    charElTemp(2, 7) = 7.628875293968000E+04;
    charElTemp(2, 8) = 8.676188537552000E+04;
    charElTemp(2, 9) = 8.714431182368000E+04;
    charElTemp(2, 10) = 8.886077063728000E+04;
    charElTemp(2, 11) = 8.981755614528000E+04;
    charElTemp(2, 12) = 8.988445919208000E+04;
    charElTemp(2, 13) = 9.042702132000000E+04;
    charElTemp(2, 14) = 9.064283760000000E+04;
    charElTemp(2, 15) = 9.111763341600000E+04;
    elDegeneracy(2, 0) = 4;
    elDegeneracy(2, 1) = 8;
    elDegeneracy(2, 2) = 2;
    elDegeneracy(2, 3) = 4;
    elDegeneracy(2, 4) = 4;
    elDegeneracy(2, 5) = 4;
    elDegeneracy(2, 6) = 4;
    elDegeneracy(2, 7) = 2;
    elDegeneracy(2, 8) = 4;
    elDegeneracy(2, 9) = 2;
    elDegeneracy(2, 10) = 4;
    elDegeneracy(2, 11) = 4;
    elDegeneracy(2, 12) = 2;
    elDegeneracy(2, 13) = 2;
    elDegeneracy(2, 14) = 2;
    elDegeneracy(2, 15) = 4;
    // N: 3 states
    charElTemp(3, 0) = 0.000000000000000E+00;
    charElTemp(3, 1) = 2.766469645581980E+04;
    charElTemp(3, 2) = 4.149309313560210E+04;
    elDegeneracy(3, 0) = 4;
    elDegeneracy(3, 1) = 10;
    elDegeneracy(3, 2) = 6;
    // O: 5 states
    charElTemp(4, 0) = 0.000000000000000E+00;
    charElTemp(4, 1) = 2.277077570280000E+02;
    charElTemp(4, 2) = 3.265688785704000E+02;
    charElTemp(4, 3) = 2.283028632262240E+04;
    charElTemp(4, 4) = 4.861993036434160E+04;
    elDegeneracy(4, 0) = 5;
    elDegeneracy(4, 1) = 3;
    elDegeneracy(4, 2) = 1;
    elDegeneracy(4, 3) = 5;
    elDegeneracy(4, 4) = 1;
    /*--- Set reaction maps ---*/
    // N2 dissociation
    reactions(0, 0, 0) = 0;
    reactions(0, 0, 1) = 0;
    reactions(0, 0, 2) = nSpecies;
    reactions(0, 1, 0) = 3;
    reactions(0, 1, 1) = 3;
    reactions(0, 1, 2) = 0;
    reactions(1, 0, 0) = 0;
    reactions(1, 0, 1) = 1;
    reactions(1, 0, 2) = nSpecies;
    reactions(1, 1, 0) = 3;
    reactions(1, 1, 1) = 3;
    reactions(1, 1, 2) = 1;
    reactions(2, 0, 0) = 0;
    reactions(2, 0, 1) = 2;
    reactions(2, 0, 2) = nSpecies;
    reactions(2, 1, 0) = 3;
    reactions(2, 1, 1) = 3;
    reactions(2, 1, 2) = 2;
    reactions(3, 0, 0) = 0;
    reactions(3, 0, 1) = 3;
    reactions(3, 0, 2) = nSpecies;
    reactions(3, 1, 0) = 3;
    reactions(3, 1, 1) = 3;
    reactions(3, 1, 2) = 3;
    reactions(4, 0, 0) = 0;
    reactions(4, 0, 1) = 4;
    reactions(4, 0, 2) = nSpecies;
    reactions(4, 1, 0) = 3;
    reactions(4, 1, 1) = 3;
    reactions(4, 1, 2) = 4;
    // O2 dissociation
    reactions(5, 0, 0) = 1;
    reactions(5, 0, 1) = 0;
    reactions(5, 0, 2) = nSpecies;
    reactions(5, 1, 0) = 4;
    reactions(5, 1, 1) = 4;
    reactions(5, 1, 2) = 0;
    reactions(6, 0, 0) = 1;
    reactions(6, 0, 1) = 1;
    reactions(6, 0, 2) = nSpecies;
    reactions(6, 1, 0) = 4;
    reactions(6, 1, 1) = 4;
    reactions(6, 1, 2) = 1;
    reactions(7, 0, 0) = 1;
    reactions(7, 0, 1) = 2;
    reactions(7, 0, 2) = nSpecies;
    reactions(7, 1, 0) = 4;
    reactions(7, 1, 1) = 4;
    reactions(7, 1, 2) = 2;
    reactions(8, 0, 0) = 1;
    reactions(8, 0, 1) = 3;
    reactions(8, 0, 2) = nSpecies;
    reactions(8, 1, 0) = 4;
    reactions(8, 1, 1) = 4;
    reactions(8, 1, 2) = 3;
    reactions(9, 0, 0) = 1;
    reactions(9, 0, 1) = 4;
    reactions(9, 0, 2) = nSpecies;
    reactions(9, 1, 0) = 4;
    reactions(9, 1, 1) = 4;
    reactions(9, 1, 2) = 4;
    // NO dissociation
    reactions(10, 0, 0) = 2;
    reactions(10, 0, 1) = 0;
    reactions(10, 0, 2) = nSpecies;
    reactions(10, 1, 0) = 3;
    reactions(10, 1, 1) = 4;
    reactions(10, 1, 2) = 0;
    reactions(11, 0, 0) = 2;
    reactions(11, 0, 1) = 1;
    reactions(11, 0, 2) = nSpecies;
    reactions(11, 1, 0) = 3;
    reactions(11, 1, 1) = 4;
    reactions(11, 1, 2) = 1;
    reactions(12, 0, 0) = 2;
    reactions(12, 0, 1) = 2;
    reactions(12, 0, 2) = nSpecies;
    reactions(12, 1, 0) = 3;
    reactions(12, 1, 1) = 4;
    reactions(12, 1, 2) = 2;
    reactions(13, 0, 0) = 2;
    reactions(13, 0, 1) = 3;
    reactions(13, 0, 2) = nSpecies;
    reactions(13, 1, 0) = 3;
    reactions(13, 1, 1) = 4;
    reactions(13, 1, 2) = 3;
    reactions(14, 0, 0) = 2;
    reactions(14, 0, 1) = 4;
    reactions(14, 0, 2) = nSpecies;
    reactions(14, 1, 0) = 3;
    reactions(14, 1, 1) = 4;
    reactions(14, 1, 2) = 4;
    // N2 + O -> NO + N
    reactions(15, 0, 0) = 0;
    reactions(15, 0, 1) = 4;
    reactions(15, 0, 2) = nSpecies;
    reactions(15, 1, 0) = 2;
    reactions(15, 1, 1) = 3;
    reactions(15, 1, 2) = nSpecies;
    // NO + O -> O2 + N
    reactions(16, 0, 0) = 2;
    reactions(16, 0, 1) = 4;
    reactions(16, 0, 2) = nSpecies;
    reactions(16, 1, 0) = 1;
    reactions(16, 1, 1) = 3;
    reactions(16, 1, 2) = nSpecies;
    /*--- Set Arrhenius coefficients for reactions ---*/
    // Pre-exponential factor
    arrheniusCoefficient[0] = 7.0E21;
    arrheniusCoefficient[1] = 7.0E21;
    arrheniusCoefficient[2] = 7.0E21;
    arrheniusCoefficient[3] = 3.0E22;
    arrheniusCoefficient[4] = 3.0E22;
    arrheniusCoefficient[5] = 2.0E21;
    arrheniusCoefficient[6] = 2.0E21;
    arrheniusCoefficient[7] = 2.0E21;
    arrheniusCoefficient[8] = 1.0E22;
    arrheniusCoefficient[9] = 1.0E22;
    arrheniusCoefficient[10] = 5.0E15;
    arrheniusCoefficient[11] = 5.0E15;
    arrheniusCoefficient[12] = 5.0E15;
    arrheniusCoefficient[13] = 1.1E17;
    arrheniusCoefficient[14] = 1.1E17;
    arrheniusCoefficient[15] = 6.4E17;
    arrheniusCoefficient[16] = 8.4E12;
    // Rate-controlling temperature exponent
    arrheniusEta[0] = -1.60;
    arrheniusEta[1] = -1.60;
    arrheniusEta[2] = -1.60;
    arrheniusEta[3] = -1.60;
    arrheniusEta[4] = -1.60;
    arrheniusEta[5] = -1.50;
    arrheniusEta[6] = -1.50;
    arrheniusEta[7] = -1.50;
    arrheniusEta[8] = -1.50;
    arrheniusEta[9] = -1.50;
    arrheniusEta[10] = 0.0;
    arrheniusEta[11] = 0.0;
    arrheniusEta[12] = 0.0;
    arrheniusEta[13] = 0.0;
    arrheniusEta[14] = 0.0;
    arrheniusEta[15] = -1.0;
    arrheniusEta[16] = 0.0;
    // Characteristic temperature
    arrheniusTheta[0] = 113200.0;
    arrheniusTheta[1] = 113200.0;
    arrheniusTheta[2] = 113200.0;
    arrheniusTheta[3] = 113200.0;
    arrheniusTheta[4] = 113200.0;
    arrheniusTheta[5] = 59500.0;
    arrheniusTheta[6] = 59500.0;
    arrheniusTheta[7] = 59500.0;
    arrheniusTheta[8] = 59500.0;
    arrheniusTheta[9] = 59500.0;
    arrheniusTheta[10] = 75500.0;
    arrheniusTheta[11] = 75500.0;
    arrheniusTheta[12] = 75500.0;
    arrheniusTheta[13] = 75500.0;
    arrheniusTheta[14] = 75500.0;
    arrheniusTheta[15] = 38400.0;
    arrheniusTheta[16] = 19450.0;
    /*--- Set rate-controlling temperature exponents ---*/
    //  -----------  Tc = Ttr^a * Tve^b  -----------
    //
    // Forward Reactions
    //   Dissociation:      a = 0.5, b = 0.5  (OR a = 0.7, b =0.3)
    //   Exchange:          a = 1,   b = 0
    //   Impact ionization: a = 0,   b = 1
    //
    // Backward Reactions
    //   Recomb ionization:      a = 0, b = 1
    //   Impact ionization:      a = 0, b = 1
    //   N2 impact dissociation: a = 0, b = 1
    //   Others:                 a = 1, b = 0
    tcfA[0] = 0.5;
    tcfB[0] = 0.5;
    tcbA[0] = 1;
    tcbB[0] = 0;
    tcfA[1] = 0.5;
    tcfB[1] = 0.5;
    tcbA[1] = 1;
    tcbB[1] = 0;
    tcfA[2] = 0.5;
    tcfB[2] = 0.5;
    tcbA[2] = 1;
    tcbB[2] = 0;
    tcfA[3] = 0.5;
    tcfB[3] = 0.5;
    tcbA[3] = 1;
    tcbB[3] = 0;
    tcfA[4] = 0.5;
    tcfB[4] = 0.5;
    tcbA[4] = 1;
    tcbB[4] = 0;
    tcfA[5] = 0.5;
    tcfB[5] = 0.5;
    tcbA[5] = 1;
    tcbB[5] = 0;
    tcfA[6] = 0.5;
    tcfB[6] = 0.5;
    tcbA[6] = 1;
    tcbB[6] = 0;
    tcfA[7] = 0.5;
    tcfB[7] = 0.5;
    tcbA[7] = 1;
    tcbB[7] = 0;
    tcfA[8] = 0.5;
    tcfB[8] = 0.5;
    tcbA[8] = 1;
    tcbB[8] = 0;
    tcfA[9] = 0.5;
    tcfB[9] = 0.5;
    tcbA[9] = 1;
    tcbB[9] = 0;
    tcfA[10] = 0.5;
    tcfB[10] = 0.5;
    tcbA[10] = 1;
    tcbB[10] = 0;
    tcfA[11] = 0.5;
    tcfB[11] = 0.5;
    tcbA[11] = 1;
    tcbB[11] = 0;
    tcfA[12] = 0.5;
    tcfB[12] = 0.5;
    tcbA[12] = 1;
    tcbB[12] = 0;
    tcfA[13] = 0.5;
    tcfB[13] = 0.5;
    tcbA[13] = 1;
    tcbB[13] = 0;
    tcfA[14] = 0.5;
    tcfB[14] = 0.5;
    tcbA[14] = 1;
    tcbB[14] = 0;
    tcfA[15] = 1.0;
    tcfB[15] = 0.0;
    tcbA[15] = 1;
    tcbB[15] = 0;
    tcfA[16] = 1.0;
    tcfB[16] = 0.0;
    tcbA[16] = 1;
    tcbB[16] = 0;
    /*--- Collision integral data ---*/
    // Index 1: collider
    // Index 2: partner
    // Index 3: A1, A2, A3
    // Omega^(1,1) ----------------------
    // N2
    omega11(0, 0, 0) = -6.0614558E-03;
    omega11(0, 0, 1) = 1.2689102E-01;
    omega11(0, 0, 2) = -1.0616948E+00;
    omega11(0, 0, 3) = 8.0955466E+02;
    omega11(0, 1, 0) = -3.7959091E-03;
    omega11(0, 1, 1) = 9.5708295E-02;
    omega11(0, 1, 2) = -1.0070611E+00;
    omega11(0, 1, 3) = 8.9392313E+02;
    omega11(0, 2, 0) = -1.9295666E-03;
    omega11(0, 2, 1) = 2.7995735E-02;
    omega11(0, 2, 2) = -3.1588514E-01;
    omega11(0, 2, 3) = 1.2880734E+02;
    omega11(0, 3, 0) = -1.0796249E-02;
    omega11(0, 3, 1) = 2.2656509E-01;
    omega11(0, 3, 2) = -1.7910602E+00;
    omega11(0, 3, 3) = 4.0455218E+03;
    omega11(0, 4, 0) = -2.7244269E-03;
    omega11(0, 4, 1) = 6.9587171E-02;
    omega11(0, 4, 2) = -7.9538667E-01;
    omega11(0, 4, 3) = 4.0673730E+02;
    // O2
    omega11(1, 0, 0) = -3.7959091E-03;
    omega11(1, 0, 1) = 9.5708295E-02;
    omega11(1, 0, 2) = -1.0070611E+00;
    omega11(1, 0, 3) = 8.9392313E+02;
    omega11(1, 1, 0) = -8.0682650E-04;
    omega11(1, 1, 1) = 1.6602480E-02;
    omega11(1, 1, 2) = -3.1472774E-01;
    omega11(1, 1, 3) = 1.4116458E+02;
    omega11(1, 2, 0) = -6.4433840E-04;
    omega11(1, 2, 1) = 8.5378580E-03;
    omega11(1, 2, 2) = -2.3225102E-01;
    omega11(1, 2, 3) = 1.1371608E+02;
    omega11(1, 3, 0) = -1.1453028E-03;
    omega11(1, 3, 1) = 1.2654140E-02;
    omega11(1, 3, 2) = -2.2435218E-01;
    omega11(1, 3, 3) = 7.7201588E+01;
    omega11(1, 4, 0) = -4.8405803E-03;
    omega11(1, 4, 1) = 1.0297688E-01;
    omega11(1, 4, 2) = -9.6876576E-01;
    omega11(1, 4, 3) = 6.1629812E+02;
    // NO
    omega11(2, 0, 0) = -1.9295666E-03;
    omega11(2, 0, 1) = 2.7995735E-02;
    omega11(2, 0, 2) = -3.1588514E-01;
    omega11(2, 0, 3) = 1.2880734E+02;
    omega11(2, 1, 0) = -6.4433840E-04;
    omega11(2, 1, 1) = 8.5378580E-03;
    omega11(2, 1, 2) = -2.3225102E-01;
    omega11(2, 1, 3) = 1.1371608E+02;
    omega11(2, 2, 0) = -0.0000000E+00;
    omega11(2, 2, 1) = -1.1056066E-02;
    omega11(2, 2, 2) = -5.9216250E-02;
    omega11(2, 2, 3) = 7.2542367E+01;
    omega11(2, 3, 0) = -1.5770918E-03;
    omega11(2, 3, 1) = 1.9578381E-02;
    omega11(2, 3, 2) = -2.7873624E-01;
    omega11(2, 3, 3) = 9.9547944E+01;
    omega11(2, 4, 0) = -1.0885815E-03;
    omega11(2, 4, 1) = 1.1883688E-02;
    omega11(2, 4, 2) = -2.1844909E-01;
    omega11(2, 4, 3) = 7.5512560E+01;
    // N
    omega11(3, 0, 0) = -1.0796249E-02;
    omega11(3, 0, 1) = 2.2656509E-01;
    omega11(3, 0, 2) = -1.7910602E+00;
    omega11(3, 0, 3) = 4.0455218E+03;
    omega11(3, 1, 0) = -1.1453028E-03;
    omega11(3, 1, 1) = 1.2654140E-02;
    omega11(3, 1, 2) = -2.2435218E-01;
    omega11(3, 1, 3) = 7.7201588E+01;
    omega11(3, 2, 0) = -1.5770918E-03;
    omega11(3, 2, 1) = 1.9578381E-02;
    omega11(3, 2, 2) = -2.7873624E-01;
    omega11(3, 2, 3) = 9.9547944E+01;
    omega11(3, 3, 0) = -9.6083779E-03;
    omega11(3, 3, 1) = 2.0938971E-01;
    omega11(3, 3, 2) = -1.7386904E+00;
    omega11(3, 3, 3) = 3.3587983E+03;
    omega11(3, 4, 0) = -7.8147689E-03;
    omega11(3, 4, 1) = 1.6792705E-01;
    omega11(3, 4, 2) = -1.4308628E+00;
    omega11(3, 4, 3) = 1.6628859E+03;
    // O
    omega11(4, 0, 0) = -2.7244269E-03;
    omega11(4, 0, 1) = 6.9587171E-02;
    omega11(4, 0, 2) = -7.9538667E-01;
    omega11(4, 0, 3) = 4.0673730E+02;
    omega11(4, 1, 0) = -4.8405803E-03;
    omega11(4, 1, 1) = 1.0297688E-01;
    omega11(4, 1, 2) = -9.6876576E-01;
    omega11(4, 1, 3) = 6.1629812E+02;
    omega11(4, 2, 0) = -1.0885815E-03;
    omega11(4, 2, 1) = 1.1883688E-02;
    omega11(4, 2, 2) = -2.1844909E-01;
    omega11(4, 2, 3) = 7.5512560E+01;
    omega11(4, 3, 0) = -7.8147689E-03;
    omega11(4, 3, 1) = 1.6792705E-01;
    omega11(4, 3, 2) = -1.4308628E+00;
    omega11(4, 3, 3) = 1.6628859E+03;
    omega11(4, 4, 0) = -6.4040535E-03;
    omega11(4, 4, 1) = 1.4629949E-01;
    omega11(4, 4, 2) = -1.3892121E+00;
    omega11(4, 4, 3) = 2.0903441E+03;

    // Omega^(2,2) ----------------------
    // N2
    omega22(0, 0, 0) = -7.6303990E-03;
    omega22(0, 0, 1) = 1.6878089E-01;
    omega22(0, 0, 2) = -1.4004234E+00;
    omega22(0, 0, 3) = 2.1427708E+03;
    omega22(0, 1, 0) = -8.0457321E-03;
    omega22(0, 1, 1) = 1.9228905E-01;
    omega22(0, 1, 2) = -1.7102854E+00;
    omega22(0, 1, 3) = 5.2213857E+03;
    omega22(0, 2, 0) = -6.8237776E-03;
    omega22(0, 2, 1) = 1.4360616E-01;
    omega22(0, 2, 2) = -1.1922240E+00;
    omega22(0, 2, 3) = 1.2433086E+03;
    omega22(0, 3, 0) = -8.3493693E-03;
    omega22(0, 3, 1) = 1.7808911E-01;
    omega22(0, 3, 2) = -1.4466155E+00;
    omega22(0, 3, 3) = 1.9324210E+03;
    omega22(0, 4, 0) = -8.3110691E-03;
    omega22(0, 4, 1) = 1.9617877E-01;
    omega22(0, 4, 2) = -1.7205427E+00;
    omega22(0, 4, 3) = 4.0812829E+03;
    // O2
    omega22(1, 0, 0) = -8.0457321E-03;
    omega22(1, 0, 1) = 1.9228905E-01;
    omega22(1, 0, 2) = -1.7102854E+00;
    omega22(1, 0, 3) = 5.2213857E+03;
    omega22(1, 1, 0) = -6.2931612E-03;
    omega22(1, 1, 1) = 1.4624645E-01;
    omega22(1, 1, 2) = -1.3006927E+00;
    omega22(1, 1, 3) = 1.8066892E+03;
    omega22(1, 2, 0) = -6.8508672E-03;
    omega22(1, 2, 1) = 1.5524564E-01;
    omega22(1, 2, 2) = -1.3479583E+00;
    omega22(1, 2, 3) = 2.0037890E+03;
    omega22(1, 3, 0) = -1.0608832E-03;
    omega22(1, 3, 1) = 1.1782595E-02;
    omega22(1, 3, 2) = -2.1246301E-01;
    omega22(1, 3, 3) = 8.4561598E+01;
    omega22(1, 4, 0) = -3.7969686E-03;
    omega22(1, 4, 1) = 7.6789981E-02;
    omega22(1, 4, 2) = -7.3056809E-01;
    omega22(1, 4, 3) = 3.3958171E+02;
    // NO
    omega22(2, 0, 0) = -6.8237776E-03;
    omega22(2, 0, 1) = 1.4360616E-01;
    omega22(2, 0, 2) = -1.1922240E+00;
    omega22(2, 0, 3) = 1.2433086E+03;
    omega22(2, 1, 0) = -6.8508672E-03;
    omega22(2, 1, 1) = 1.5524564E-01;
    omega22(2, 1, 2) = -1.3479583E+00;
    omega22(2, 1, 3) = 2.0037890E+03;
    omega22(2, 2, 0) = -7.4942466E-03;
    omega22(2, 2, 1) = 1.6626193E-01;
    omega22(2, 2, 2) = -1.4107027E+00;
    omega22(2, 2, 3) = 2.3097604E+03;
    omega22(2, 3, 0) = -1.4719259E-03;
    omega22(2, 3, 1) = 1.8446968E-02;
    omega22(2, 3, 2) = -2.6460411E-01;
    omega22(2, 3, 3) = 1.0911124E+02;
    omega22(2, 4, 0) = -1.0066279E-03;
    omega22(2, 4, 1) = 1.1029264E-02;
    omega22(2, 4, 2) = -2.0671266E-01;
    omega22(2, 4, 3) = 8.2644384E+01;
    // N
    omega22(3, 0, 0) = -8.3493693E-03;
    omega22(3, 0, 1) = 1.7808911E-01;
    omega22(3, 0, 2) = -1.4466155E+00;
    omega22(3, 0, 3) = 1.9324210E+03;
    omega22(3, 1, 0) = -1.0608832E-03;
    omega22(3, 1, 1) = 1.1782595E-02;
    omega22(3, 1, 2) = -2.1246301E-01;
    omega22(3, 1, 3) = 8.4561598E+01;
    omega22(3, 2, 0) = -1.4719259E-03;
    omega22(3, 2, 1) = 1.8446968E-02;
    omega22(3, 2, 2) = -2.6460411E-01;
    omega22(3, 2, 3) = 1.0911124E+02;
    omega22(3, 3, 0) = -7.7439615E-03;
    omega22(3, 3, 1) = 1.7129007E-01;
    omega22(3, 3, 2) = -1.4809088E+00;
    omega22(3, 3, 3) = 2.1284951E+03;
    omega22(3, 4, 0) = -5.0478143E-03;
    omega22(3, 4, 1) = 1.0236186E-01;
    omega22(3, 4, 2) = -9.0058935E-01;
    omega22(3, 4, 3) = 4.4472565E+02;
    // O
    omega22(4, 0, 0) = -8.3110691E-03;
    omega22(4, 0, 1) = 1.9617877E-01;
    omega22(4, 0, 2) = -1.7205427E+00;
    omega22(4, 0, 3) = 4.0812829E+03;
    omega22(4, 1, 0) = -3.7969686E-03;
    omega22(4, 1, 1) = 7.6789981E-02;
    omega22(4, 1, 2) = -7.3056809E-01;
    omega22(4, 1, 3) = 3.3958171E+02;
    omega22(4, 2, 0) = -1.0066279E-03;
    omega22(4, 2, 1) = 1.1029264E-02;
    omega22(4, 2, 2) = -2.0671266E-01;
    omega22(4, 2, 3) = 8.2644384E+01;
    omega22(4, 3, 0) = -5.0478143E-03;
    omega22(4, 3, 1) = 1.0236186E-01;
    omega22(4, 3, 2) = -9.0058935E-01;
    omega22(4, 3, 3) = 4.4472565E+02;
    omega22(4, 4, 0) = -4.2451096E-03;
    omega22(4, 4, 1) = 9.6820337E-02;
    omega22(4, 4, 2) = -9.9770795E-01;
    omega22(4, 4, 3) = 8.3320644E+02;

    // Creation/Destruction (+1/-1), Index of monoatomic reactants
    // Monoatomic species (N,O) recombine into diaatomic (N2, O2)
    catRecombTable(0, 0) = 1;
    catRecombTable(0, 1) = 3;
    catRecombTable(1, 0) = 1;
    catRecombTable(1, 1) = 4;
    catRecombTable(2, 0) = 0;
    catRecombTable(2, 1) = 0;
    catRecombTable(3, 0) = -1;
    catRecombTable(3, 1) = 3;
    catRecombTable(4, 0) = -1;
    catRecombTable(4, 1) = 4;

    /*--- Values used in the Sutherland's formula. ---*/
    if (viscous) {
      // F.M. White, Viscous Fluid Flow, 3rd ed., McGraw-Hill, 2006.
      kRef[0] = 0.0241;
      muRef[0] = 1.716E-5;
      smRef[0] = 111.0;
      skRef[0] = 194.0;
    }

  } else if (gasModel == "AIR-7") {
    /*--- Check for errors in the initialization ---*/
    if (nSpecies != 7) {
      SU2_MPI::Error("CONFIG ERROR: nSpecies mismatch between gas model & gas composition", CURRENT_FUNCTION);
    }

    mf = 0.0;
    for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) mf += massFracFreestream[iSpecies];
    if (fabs(mf - 1.0) > MASSFRAC_SUM_TOL) {
      SU2_MPI::Error(MassFracSumErrorMessage(mf), CURRENT_FUNCTION);
    }

    /*--- Define parameters of the gas model ---*/
    gamma = 1.4;
    nReactions = 22;
    ionization = true;

    reactions.resize(nReactions, 2, 6, 0.0);
    arrheniusCoefficient.resize(nReactions, 0.0);
    arrheniusEta.resize(nReactions, 0.0);
    arrheniusTheta.resize(nReactions, 0.0);
    tcfA.resize(nReactions, 0.0);
    tcfB.resize(nReactions, 0.0);
    tcbA.resize(nReactions, 0.0);
    tcbB.resize(nReactions, 0.0);

    /*--- Assign gas properties ---*/
    // Rotational modes of energy storage
    rotationModes[0] = 0.0;  // e-
    rotationModes[1] = 2.0;  // N2
    rotationModes[2] = 2.0;  // O2
    rotationModes[3] = 2.0;  // NO
    rotationModes[4] = 0.0;  // N
    rotationModes[5] = 0.0;  // O
    rotationModes[6] = 2.0;  // NO+

    // Molar mass [kg/kmol]
    molarMass[0] = 5.4858E-04;         // e-
    molarMass[1] = 2.0 * 14.0067;      // N2
    molarMass[2] = 2.0 * 15.9994;      // O2
    molarMass[3] = 14.0067 + 15.9994;  // NO
    molarMass[4] = 14.0067;            // N
    molarMass[5] = 15.9994;            // O
    molarMass[6] = 14.0067 + 15.9994;  // NO+

    // Characteristic vibrational temperatures
    charVibTemp[0] = 0.0;     // e-
    charVibTemp[1] = 3395.0;  // N2
    charVibTemp[2] = 2239.0;  // O2
    charVibTemp[3] = 2817.0;  // NO
    charVibTemp[4] = 0.0;     // N
    charVibTemp[5] = 0.0;     // O
    charVibTemp[6] = 2817.0;  // NO+

    // Formation enthalpy: (Scalabrin values, J/kg)
    enthalpyFormation[0] = 0.0;     // e-
    enthalpyFormation[1] = 0.0;     // N2
    enthalpyFormation[2] = 0.0;     // O2
    enthalpyFormation[3] = 3.0E6;   // NO
    enthalpyFormation[4] = 3.36E7;  // N
    enthalpyFormation[5] = 1.54E7;  // O
    enthalpyFormation[6] = 3.28E7;  // NO+

    // Reference temperature (JANAF values, [K])
    refTemperature[0] = 0.0;
    refTemperature[1] = 0.0;
    refTemperature[2] = 0.0;
    refTemperature[3] = 0.0;
    refTemperature[4] = 0.0;
    refTemperature[5] = 0.0;
    refTemperature[6] = 0.0;

    // Blottner viscosity coefficients
    // A                        // B                        // C
    blottner(0, 0) = 0.00E+0;
    blottner(0, 1) = 0.00E+0;
    blottner(0, 2) = -1.20E1;  // e-
    blottner(1, 0) = 2.68E-2;
    blottner(1, 1) = 3.18E-1;
    blottner(1, 2) = -1.13E1;  // N2
    blottner(2, 0) = 4.49E-2;
    blottner(2, 1) = -8.26E-2;
    blottner(2, 2) = -9.20E0;  // O2
    blottner(3, 0) = 4.36E-2;
    blottner(3, 1) = -3.36E-2;
    blottner(3, 2) = -9.58E0;  // NO
    blottner(4, 0) = 1.16E-2;
    blottner(4, 1) = 6.03E-1;
    blottner(4, 2) = -1.24E1;  // N
    blottner(5, 0) = 2.03E-2;
    blottner(5, 1) = 4.29E-1;
    blottner(5, 2) = -1.16E1;  // O
    blottner(6, 0) = 3.02E-1;
    blottner(6, 1) = -3.50E0;
    blottner(6, 2) = -3.74E0;  // NO+

    // Number of electron states
    nElStates[0] = 1;   // e-
    nElStates[1] = 15;  // N2
    nElStates[2] = 7;   // O2
    nElStates[3] = 16;  // NO
    nElStates[4] = 3;   // N
    nElStates[5] = 5;   // O
    nElStates[6] = 8;   // NO+

    for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) maxEl = max(maxEl, nElStates[iSpecies]);

    /*--- Allocate and initialize electron data arrays ---*/
    charElTemp.resize(nSpecies, maxEl) = su2double(0.0);
    elDegeneracy.resize(nSpecies, maxEl) = su2double(0.0);

    // e: 1 state
    charElTemp(0, 0) = 0.000000000000000E+00;
    elDegeneracy(0, 0) = 1;

    // N2: 15 states
    charElTemp(1, 0) = 0.000000000000000E+00;
    charElTemp(1, 1) = 7.223156514095200E+04;
    charElTemp(1, 2) = 8.577862640384000E+04;
    charElTemp(1, 3) = 8.605026716160000E+04;
    charElTemp(1, 4) = 9.535118627874400E+04;
    charElTemp(1, 5) = 9.805635702203200E+04;
    charElTemp(1, 6) = 9.968267656935200E+04;
    charElTemp(1, 7) = 1.048976467715200E+05;
    charElTemp(1, 8) = 1.116489555200000E+05;
    charElTemp(1, 9) = 1.225836470400000E+05;
    charElTemp(1, 10) = 1.248856873600000E+05;
    charElTemp(1, 11) = 1.282476158188320E+05;
    charElTemp(1, 12) = 1.338060936000000E+05;
    charElTemp(1, 13) = 1.404296391107200E+05;
    charElTemp(1, 14) = 1.504958859200000E+05;
    elDegeneracy(1, 0) = 1;
    elDegeneracy(1, 1) = 3;
    elDegeneracy(1, 2) = 6;
    elDegeneracy(1, 3) = 6;
    elDegeneracy(1, 4) = 3;
    elDegeneracy(1, 5) = 1;
    elDegeneracy(1, 6) = 2;
    elDegeneracy(1, 7) = 2;
    elDegeneracy(1, 8) = 5;
    elDegeneracy(1, 9) = 1;
    elDegeneracy(1, 10) = 6;
    elDegeneracy(1, 11) = 6;
    elDegeneracy(1, 12) = 10;
    elDegeneracy(1, 13) = 6;
    elDegeneracy(1, 14) = 6;
    // O2: 7 states
    charElTemp(2, 0) = 0.000000000000000E+00;
    charElTemp(2, 1) = 1.139156019700800E+04;
    charElTemp(2, 2) = 1.898473947826400E+04;
    charElTemp(2, 3) = 4.755973576639200E+04;
    charElTemp(2, 4) = 4.991242097343200E+04;
    charElTemp(2, 5) = 5.092268575561600E+04;
    charElTemp(2, 6) = 7.189863255967200E+04;
    elDegeneracy(2, 0) = 3;
    elDegeneracy(2, 1) = 2;
    elDegeneracy(2, 2) = 1;
    elDegeneracy(2, 3) = 1;
    elDegeneracy(2, 4) = 6;
    elDegeneracy(2, 5) = 3;
    elDegeneracy(2, 6) = 3;
    // NO: 16 states
    charElTemp(3, 0) = 0.000000000000000E+00;
    charElTemp(3, 1) = 5.467345760000000E+04;
    charElTemp(3, 2) = 6.317139627802400E+04;
    charElTemp(3, 3) = 6.599450342445600E+04;
    charElTemp(3, 4) = 6.906120960000000E+04;
    charElTemp(3, 5) = 7.049998480000000E+04;
    charElTemp(3, 6) = 7.491055017560000E+04;
    charElTemp(3, 7) = 7.628875293968000E+04;
    charElTemp(3, 8) = 8.676188537552000E+04;
    charElTemp(3, 9) = 8.714431182368000E+04;
    charElTemp(3, 10) = 8.886077063728000E+04;
    charElTemp(3, 11) = 8.981755614528000E+04;
    charElTemp(3, 12) = 8.988445919208000E+04;
    charElTemp(3, 13) = 9.042702132000000E+04;
    charElTemp(3, 14) = 9.064283760000000E+04;
    charElTemp(3, 15) = 9.111763341600000E+04;
    elDegeneracy(3, 0) = 4;
    elDegeneracy(3, 1) = 8;
    elDegeneracy(3, 2) = 2;
    elDegeneracy(3, 3) = 4;
    elDegeneracy(3, 4) = 4;
    elDegeneracy(3, 5) = 4;
    elDegeneracy(3, 6) = 4;
    elDegeneracy(3, 7) = 2;
    elDegeneracy(3, 8) = 4;
    elDegeneracy(3, 9) = 2;
    elDegeneracy(3, 10) = 4;
    elDegeneracy(3, 11) = 4;
    elDegeneracy(3, 12) = 2;
    elDegeneracy(3, 13) = 2;
    elDegeneracy(3, 14) = 2;
    elDegeneracy(3, 15) = 4;
    // N: 3 states
    charElTemp(4, 0) = 0.000000000000000E+00;
    charElTemp(4, 1) = 2.766469645581980E+04;
    charElTemp(4, 2) = 4.149309313560210E+04;
    elDegeneracy(4, 0) = 4;
    elDegeneracy(4, 1) = 10;
    elDegeneracy(4, 2) = 6;
    // O: 5 states
    charElTemp(5, 0) = 0.000000000000000E+00;
    charElTemp(5, 1) = 2.277077570280000E+02;
    charElTemp(5, 2) = 3.265688785704000E+02;
    charElTemp(5, 3) = 2.283028632262240E+04;
    charElTemp(5, 4) = 4.861993036434160E+04;
    elDegeneracy(5, 0) = 5;
    elDegeneracy(5, 1) = 3;
    elDegeneracy(5, 2) = 1;
    elDegeneracy(5, 3) = 5;
    elDegeneracy(5, 4) = 1;
    // NO+: 8 states
    charElTemp(6, 0) = 0.000000000000000E+00;
    charElTemp(6, 1) = 7.508967768800000E+04;
    charElTemp(6, 2) = 8.525462447600000E+04;
    charElTemp(6, 3) = 8.903572570160000E+04;
    charElTemp(6, 4) = 9.746982592400000E+04;
    charElTemp(6, 5) = 1.000553049584000E+05;
    charElTemp(6, 6) = 1.028033655904000E+05;
    charElTemp(6, 7) = 1.057138639424800E+05;
    elDegeneracy(6, 0) = 1;
    elDegeneracy(6, 1) = 3;
    elDegeneracy(6, 2) = 6;
    elDegeneracy(6, 3) = 6;
    elDegeneracy(6, 4) = 3;
    elDegeneracy(6, 5) = 1;
    elDegeneracy(6, 6) = 2;
    elDegeneracy(6, 7) = 2;

    /*--- Set reaction maps ---*/
    // N2 dissociation
    reactions(0, 0, 0) = 1;
    reactions(0, 0, 1) = 1;
    reactions(0, 0, 2) = nSpecies;
    reactions(0, 1, 0) = 4;
    reactions(0, 1, 1) = 4;
    reactions(0, 1, 2) = 1;
    reactions(1, 0, 0) = 1;
    reactions(1, 0, 1) = 2;
    reactions(1, 0, 2) = nSpecies;
    reactions(1, 1, 0) = 4;
    reactions(1, 1, 1) = 4;
    reactions(1, 1, 2) = 2;
    reactions(2, 0, 0) = 1;
    reactions(2, 0, 1) = 3;
    reactions(2, 0, 2) = nSpecies;
    reactions(2, 1, 0) = 4;
    reactions(2, 1, 1) = 4;
    reactions(2, 1, 2) = 3;
    reactions(3, 0, 0) = 1;
    reactions(3, 0, 1) = 4;
    reactions(3, 0, 2) = nSpecies;
    reactions(3, 1, 0) = 4;
    reactions(3, 1, 1) = 4;
    reactions(3, 1, 2) = 4;
    reactions(4, 0, 0) = 1;
    reactions(4, 0, 1) = 5;
    reactions(4, 0, 2) = nSpecies;
    reactions(4, 1, 0) = 4;
    reactions(4, 1, 1) = 4;
    reactions(4, 1, 2) = 5;
    reactions(5, 0, 0) = 1;
    reactions(5, 0, 1) = 6;
    reactions(5, 0, 2) = nSpecies;
    reactions(5, 1, 0) = 4;
    reactions(5, 1, 1) = 4;
    reactions(5, 1, 2) = 6;
    // O2 dissociation
    reactions(6, 0, 0) = 2;
    reactions(6, 0, 1) = 1;
    reactions(6, 0, 2) = nSpecies;
    reactions(6, 1, 0) = 5;
    reactions(6, 1, 1) = 5;
    reactions(6, 1, 2) = 1;
    reactions(7, 0, 0) = 2;
    reactions(7, 0, 1) = 2;
    reactions(7, 0, 2) = nSpecies;
    reactions(7, 1, 0) = 5;
    reactions(7, 1, 1) = 5;
    reactions(7, 1, 2) = 2;
    reactions(8, 0, 0) = 2;
    reactions(8, 0, 1) = 3;
    reactions(8, 0, 2) = nSpecies;
    reactions(8, 1, 0) = 5;
    reactions(8, 1, 1) = 5;
    reactions(8, 1, 2) = 3;
    reactions(9, 0, 0) = 2;
    reactions(9, 0, 1) = 4;
    reactions(9, 0, 2) = nSpecies;
    reactions(9, 1, 0) = 5;
    reactions(9, 1, 1) = 5;
    reactions(9, 1, 2) = 4;
    reactions(10, 0, 0) = 2;
    reactions(10, 0, 1) = 5;
    reactions(10, 0, 2) = nSpecies;
    reactions(10, 1, 0) = 5;
    reactions(10, 1, 1) = 5;
    reactions(10, 1, 2) = 5;
    reactions(11, 0, 0) = 2;
    reactions(11, 0, 1) = 6;
    reactions(11, 0, 2) = nSpecies;
    reactions(11, 1, 0) = 5;
    reactions(11, 1, 1) = 5;
    reactions(11, 1, 2) = 6;
    // NO dissociation
    reactions(12, 0, 0) = 3;
    reactions(12, 0, 1) = 1;
    reactions(12, 0, 2) = nSpecies;
    reactions(12, 1, 0) = 4;
    reactions(12, 1, 1) = 5;
    reactions(12, 1, 2) = 1;
    reactions(13, 0, 0) = 3;
    reactions(13, 0, 1) = 2;
    reactions(13, 0, 2) = nSpecies;
    reactions(13, 1, 0) = 4;
    reactions(13, 1, 1) = 5;
    reactions(13, 1, 2) = 2;
    reactions(14, 0, 0) = 3;
    reactions(14, 0, 1) = 3;
    reactions(14, 0, 2) = nSpecies;
    reactions(14, 1, 0) = 4;
    reactions(14, 1, 1) = 5;
    reactions(14, 1, 2) = 3;
    reactions(15, 0, 0) = 3;
    reactions(15, 0, 1) = 4;
    reactions(15, 0, 2) = nSpecies;
    reactions(15, 1, 0) = 4;
    reactions(15, 1, 1) = 5;
    reactions(15, 1, 2) = 4;
    reactions(16, 0, 0) = 3;
    reactions(16, 0, 1) = 5;
    reactions(16, 0, 2) = nSpecies;
    reactions(16, 1, 0) = 4;
    reactions(16, 1, 1) = 5;
    reactions(16, 1, 2) = 5;
    reactions(17, 0, 0) = 3;
    reactions(17, 0, 1) = 6;
    reactions(17, 0, 2) = nSpecies;
    reactions(17, 1, 0) = 4;
    reactions(17, 1, 1) = 5;
    reactions(17, 1, 2) = 6;
    // N2 + O -> NO + N
    reactions(18, 0, 0) = 1;
    reactions(18, 0, 1) = 5;
    reactions(18, 0, 2) = nSpecies;
    reactions(18, 1, 0) = 3;
    reactions(18, 1, 1) = 4;
    reactions(18, 1, 2) = nSpecies;
    // NO + O -> O2 + N
    reactions(19, 0, 0) = 3;
    reactions(19, 0, 1) = 5;
    reactions(19, 0, 2) = nSpecies;
    reactions(19, 1, 0) = 2;
    reactions(19, 1, 1) = 4;
    reactions(19, 1, 2) = nSpecies;
    // N + O -> NO+ + e
    reactions(20, 0, 0) = 4;
    reactions(20, 0, 1) = 5;
    reactions(20, 0, 2) = nSpecies;
    reactions(20, 1, 0) = 6;
    reactions(20, 1, 1) = 0;
    reactions(20, 1, 2) = nSpecies;
    // N2 + e -> N + N + e
    reactions(21, 0, 0) = 1;
    reactions(21, 0, 1) = 0;
    reactions(21, 0, 2) = nSpecies;
    reactions(21, 1, 0) = 4;
    reactions(21, 1, 1) = 4;
    reactions(21, 1, 2) = 0;

    /*--- Set Arrhenius coefficients for reactions ---*/
    // Pre-exponential factor
    arrheniusCoefficient[0] = 7.0E21;
    arrheniusCoefficient[1] = 7.0E21;
    arrheniusCoefficient[2] = 7.0E21;
    arrheniusCoefficient[3] = 3.0E22;
    arrheniusCoefficient[4] = 3.0E22;
    arrheniusCoefficient[5] = 7.0E21;
    arrheniusCoefficient[6] = 2.0E21;
    arrheniusCoefficient[7] = 2.0E21;
    arrheniusCoefficient[8] = 2.0E21;
    arrheniusCoefficient[9] = 1.0E22;
    arrheniusCoefficient[10] = 1.0E22;
    arrheniusCoefficient[11] = 2.0E21;
    arrheniusCoefficient[12] = 5.0E15;
    arrheniusCoefficient[13] = 5.0E15;
    arrheniusCoefficient[14] = 5.0E15;
    arrheniusCoefficient[15] = 1.1E17;
    arrheniusCoefficient[16] = 1.1E17;
    arrheniusCoefficient[17] = 5.0E15;
    arrheniusCoefficient[18] = 6.4E17;
    arrheniusCoefficient[19] = 8.4E12;
    arrheniusCoefficient[20] = 5.3E12;
    arrheniusCoefficient[21] = 3.0E24;

    // Rate-controlling temperature exponent
    arrheniusEta[0] = -1.60;
    arrheniusEta[1] = -1.60;
    arrheniusEta[2] = -1.60;
    arrheniusEta[3] = -1.60;
    arrheniusEta[4] = -1.60;
    arrheniusEta[5] = -1.60;
    arrheniusEta[6] = -1.50;
    arrheniusEta[7] = -1.50;
    arrheniusEta[8] = -1.50;
    arrheniusEta[9] = -1.50;
    arrheniusEta[10] = -1.50;
    arrheniusEta[11] = -1.50;
    arrheniusEta[12] = 0.0;
    arrheniusEta[13] = 0.0;
    arrheniusEta[14] = 0.0;
    arrheniusEta[15] = 0.0;
    arrheniusEta[16] = 0.0;
    arrheniusEta[17] = 0.0;
    arrheniusEta[18] = -1.0;
    arrheniusEta[19] = 0.0;
    arrheniusEta[20] = 0.0;
    arrheniusEta[21] = -1.60;

    // Characteristic temperature
    arrheniusTheta[0] = 113200.0;
    arrheniusTheta[1] = 113200.0;
    arrheniusTheta[2] = 113200.0;
    arrheniusTheta[3] = 113200.0;
    arrheniusTheta[4] = 113200.0;
    arrheniusTheta[5] = 113200.0;
    arrheniusTheta[6] = 59500.0;
    arrheniusTheta[7] = 59500.0;
    arrheniusTheta[8] = 59500.0;
    arrheniusTheta[9] = 59500.0;
    arrheniusTheta[10] = 59500.0;
    arrheniusTheta[11] = 59500.0;
    arrheniusTheta[12] = 75500.0;
    arrheniusTheta[13] = 75500.0;
    arrheniusTheta[14] = 75500.0;
    arrheniusTheta[15] = 75500.0;
    arrheniusTheta[16] = 75500.0;
    arrheniusTheta[17] = 75500.0;
    arrheniusTheta[18] = 38400.0;
    arrheniusTheta[19] = 19450.0;
    arrheniusTheta[20] = 31900.0;
    arrheniusTheta[21] = 113200.0;

    /*--- Set rate-controlling temperature exponents ---*/
    //  -----------  Tc = Ttr^a * Tve^b  -----------
    //
    // Forward Reactions
    //   Dissociation:         a = 0.5, b = 0.5  (OR a = 0.7, b =0.3)
    //   Exchange:             a = 1,   b = 0
    //   Associative ion...    a = 1,   b = 0  ???
    //   E Impact dissociation a = 0,   b = 1
    //   E Impact ionization:  a = 0,   b = 1
    //
    // Backward Reactions
    //   Dissociation:           a = 1,   b = 0
    //   Exchange:               a = 1,   b = 0
    //   Associative  ion...     a = 0.5, b = 0.5
    //   E Impact ionization:    a = 0,   b = 1
    //   E Impact dissocitation: a = 0.5, b = 0.5 ???
    //   N2 impact dissociation: a = 0,   b = 1
    //   Others:                 a = 1,   b = 0
    tcfA[0] = 0.5;
    tcfB[0] = 0.5;
    tcbA[0] = 1;
    tcbB[0] = 0;
    tcfA[1] = 0.5;
    tcfB[1] = 0.5;
    tcbA[1] = 1;
    tcbB[1] = 0;
    tcfA[2] = 0.5;
    tcfB[2] = 0.5;
    tcbA[2] = 1;
    tcbB[2] = 0;
    tcfA[3] = 0.5;
    tcfB[3] = 0.5;
    tcbA[3] = 1;
    tcbB[3] = 0;
    tcfA[4] = 0.5;
    tcfB[4] = 0.5;
    tcbA[4] = 1;
    tcbB[4] = 0;
    tcfA[5] = 0.5;
    tcfB[5] = 0.5;
    tcbA[5] = 1;
    tcbB[5] = 0;
    tcfA[6] = 0.5;
    tcfB[6] = 0.5;
    tcbA[6] = 1;
    tcbB[6] = 0;
    tcfA[7] = 0.5;
    tcfB[7] = 0.5;
    tcbA[7] = 1;
    tcbB[7] = 0;
    tcfA[8] = 0.5;
    tcfB[8] = 0.5;
    tcbA[8] = 1;
    tcbB[8] = 0;
    tcfA[9] = 0.5;
    tcfB[9] = 0.5;
    tcbA[9] = 1;
    tcbB[9] = 0;
    tcfA[10] = 0.5;
    tcfB[10] = 0.5;
    tcbA[10] = 1;
    tcbB[10] = 0;
    tcfA[11] = 0.5;
    tcfB[11] = 0.5;
    tcbA[11] = 1;
    tcbB[11] = 0;
    tcfA[12] = 0.5;
    tcfB[12] = 0.5;
    tcbA[12] = 1;
    tcbB[12] = 0;
    tcfA[13] = 0.5;
    tcfB[13] = 0.5;
    tcbA[13] = 1;
    tcbB[13] = 0;
    tcfA[14] = 0.5;
    tcfB[14] = 0.5;
    tcbA[14] = 1;
    tcbB[14] = 0;
    tcfA[15] = 0.5;
    tcfB[15] = 0.5;
    tcbA[15] = 1;
    tcbB[15] = 0;
    tcfA[16] = 0.5;
    tcfB[16] = 0.5;
    tcbA[16] = 1;
    tcbB[16] = 0;
    tcfA[17] = 0.5;
    tcfB[17] = 0.5;
    tcbA[17] = 1;
    tcbB[17] = 0;
    tcfA[18] = 1.0;
    tcfB[18] = 0.0;
    tcbA[18] = 1;
    tcbB[18] = 0;
    tcfA[19] = 1.0;
    tcfB[19] = 0.0;
    tcbA[19] = 1;
    tcbB[19] = 0;
    tcfA[20] = 1.0;
    tcfB[20] = 0.0;
    tcbA[20] = 0.5;
    tcbB[20] = 0.5;
    tcfA[21] = 0.0;
    tcfB[21] = 1.0;
    tcbA[21] = 0;
    tcbB[21] = 1;

    /*--- Collision integral data ---*/
    // Index 1: collider
    // Index 2: partner
    // Index 3: A1, A2, A3

    // Omega^(1,1) ----------------------
    omega11(0, 0, 0) = -1.000000E+00;
    omega11(0, 0, 1) = -1.000000E+00;
    omega11(0, 0, 2) = -1.000000E+00;
    omega11(0, 0, 3) = -1.000000E+00;
    omega11(0, 1, 0) = -1.0525124E-02;
    omega11(0, 1, 1) = 1.3498950E-01;
    omega11(0, 1, 2) = 1.2524805E-01;
    omega11(0, 1, 3) = 1.5066506E-01;
    omega11(0, 2, 0) = 2.3527001E-02;
    omega11(0, 2, 1) = -6.9632323E-01;
    omega11(0, 2, 2) = 6.8035475E+00;
    omega11(0, 2, 3) = 1.8335509E-09;
    omega11(0, 3, 0) = 1.0414818E-01;
    omega11(0, 3, 1) = -2.8369126E+00;
    omega11(0, 3, 2) = 2.5323135E+01;
    omega11(0, 3, 3) = 7.7138358E-32;
    omega11(0, 4, 0) = 0.0000000E+00;
    omega11(0, 4, 1) = 1.6554247E-01;
    omega11(0, 4, 2) = -3.4986344E+00;
    omega11(0, 4, 3) = 5.9268038E+08;
    omega11(0, 5, 0) = 9.9865506E-03;
    omega11(0, 5, 1) = -2.7407431E-01;
    omega11(0, 5, 2) = 2.6561032E+00;
    omega11(0, 5, 3) = 4.3080676E-04;
    omega11(0, 6, 0) = 1.0000000E+00;
    omega11(0, 6, 1) = 1.0000000E+00;
    omega11(0, 6, 2) = 1.0000000E+00;
    omega11(0, 6, 3) = 1.0000000E+00;
    // N2
    omega11(1, 0, 0) = -1.0525124E-02;
    omega11(1, 0, 1) = 1.3498950E-01;
    omega11(1, 0, 2) = 1.2524805E-01;
    omega11(1, 0, 3) = 1.5066506E-01;
    omega11(1, 1, 0) = -6.0614558E-03;
    omega11(1, 1, 1) = 1.2689102E-01;
    omega11(1, 1, 2) = -1.0616948E+00;
    omega11(1, 1, 3) = 8.0955466E+02;
    omega11(1, 2, 0) = -3.7959091E-03;
    omega11(1, 2, 1) = 9.5708295E-02;
    omega11(1, 2, 2) = -1.0070611E+00;
    omega11(1, 2, 3) = 8.9392313E+02;
    omega11(1, 3, 0) = -1.9295666E-03;
    omega11(1, 3, 1) = 2.7995735E-02;
    omega11(1, 3, 2) = -3.1588514E-01;
    omega11(1, 3, 3) = 1.2880734E+02;
    omega11(1, 4, 0) = -1.0796249E-02;
    omega11(1, 4, 1) = 2.2656509E-01;
    omega11(1, 4, 2) = -1.7910602E+00;
    omega11(1, 4, 3) = 4.0455218E+03;
    omega11(1, 5, 0) = -2.7244269E-03;
    omega11(1, 5, 1) = 6.9587171E-02;
    omega11(1, 5, 2) = -7.9538667E-01;
    omega11(1, 5, 3) = 4.0673730E+02;
    omega11(1, 6, 0) = 0.0000000E+00;
    omega11(1, 6, 1) = 9.1205839E-02;
    omega11(1, 6, 2) = -1.8728231E+00;
    omega11(1, 6, 3) = 2.4432020E+05;
    // O2
    omega11(2, 0, 0) = 2.3527001E-02;
    omega11(2, 0, 1) = -6.9632323E-01;
    omega11(2, 0, 2) = 6.8035475E+00;
    omega11(2, 0, 3) = 1.8335509E-09;
    omega11(2, 1, 0) = -3.7959091E-03;
    omega11(2, 1, 1) = 9.5708295E-02;
    omega11(2, 1, 2) = -1.0070611E+00;
    omega11(2, 1, 3) = 8.9392313E+02;
    omega11(2, 2, 0) = -8.0682650E-04;
    omega11(2, 2, 1) = 1.6602480E-02;
    omega11(2, 2, 2) = -3.1472774E-01;
    omega11(2, 2, 3) = 1.4116458E+02;
    omega11(2, 3, 0) = -6.4433840E-04;
    omega11(2, 3, 1) = 8.5378580E-03;
    omega11(2, 3, 2) = -2.3225102E-01;
    omega11(2, 3, 3) = 1.1371608E+02;
    omega11(2, 4, 0) = -1.1453028E-03;
    omega11(2, 4, 1) = 1.2654140E-02;
    omega11(2, 4, 2) = -2.2435218E-01;
    omega11(2, 4, 3) = 7.7201588E+01;
    omega11(2, 5, 0) = -4.8405803E-03;
    omega11(2, 5, 1) = 1.0297688E-01;
    omega11(2, 5, 2) = -9.6876576E-01;
    omega11(2, 5, 3) = 6.1629812E+02;
    omega11(2, 6, 0) = -3.7822765E-03;
    omega11(2, 6, 1) = 1.7967016E-01;
    omega11(2, 6, 2) = -2.5409098E+00;
    omega11(2, 6, 3) = 1.1840435E+06;
    // NO
    omega11(3, 0, 0) = 1.0414818E-01;
    omega11(3, 0, 1) = -2.8369126E+00;
    omega11(3, 0, 2) = 2.5323135E+01;
    omega11(3, 0, 3) = 7.7138358E-32;
    omega11(3, 1, 0) = -1.9295666E-03;
    omega11(3, 1, 1) = 2.7995735E-02;
    omega11(3, 1, 2) = -3.1588514E-01;
    omega11(3, 1, 3) = 1.2880734E+02;
    omega11(3, 2, 0) = -6.4433840E-04;
    omega11(3, 2, 1) = 8.5378580E-03;
    omega11(3, 2, 2) = -2.3225102E-01;
    omega11(3, 2, 3) = 1.1371608E+02;
    omega11(3, 3, 0) = -0.0000000E+00;
    omega11(3, 3, 1) = -1.1056066E-02;
    omega11(3, 3, 2) = -5.9216250E-02;
    omega11(3, 3, 3) = 7.2542367E+01;
    omega11(3, 4, 0) = -1.5770918E-03;
    omega11(3, 4, 1) = 1.9578381E-02;
    omega11(3, 4, 2) = -2.7873624E-01;
    omega11(3, 4, 3) = 9.9547944E+01;
    omega11(3, 5, 0) = -1.0885815E-03;
    omega11(3, 5, 1) = 1.1883688E-02;
    omega11(3, 5, 2) = -2.1844909E-01;
    omega11(3, 5, 3) = 7.5512560E+01;
    omega11(3, 6, 0) = -8.1158474E-03;
    omega11(3, 6, 1) = 2.1474280E-01;
    omega11(3, 6, 2) = -2.0148450E+00;
    omega11(3, 6, 3) = 6.2986385E+04;
    // N
    omega11(4, 0, 0) = 0.0000000E+00;
    omega11(4, 0, 1) = 1.6554247E-01;
    omega11(4, 0, 2) = -3.4986344E+00;
    omega11(4, 0, 3) = 5.9268038E+08;
    omega11(4, 1, 0) = -1.0796249E-02;
    omega11(4, 1, 1) = 2.2656509E-01;
    omega11(4, 1, 2) = -1.7910602E+00;
    omega11(4, 1, 3) = 4.0455218E+03;
    omega11(4, 2, 0) = -1.1453028E-03;
    omega11(4, 2, 1) = 1.2654140E-02;
    omega11(4, 2, 2) = -2.2435218E-01;
    omega11(4, 2, 3) = 7.7201588E+01;
    omega11(4, 3, 0) = -1.5770918E-03;
    omega11(4, 3, 1) = 1.9578381E-02;
    omega11(4, 3, 2) = -2.7873624E-01;
    omega11(4, 3, 3) = 9.9547944E+01;
    omega11(4, 4, 0) = -9.6083779E-03;
    omega11(4, 4, 1) = 2.0938971E-01;
    omega11(4, 4, 2) = -1.7386904E+00;
    omega11(4, 4, 3) = 3.3587983E+03;
    omega11(4, 5, 0) = -7.8147689E-03;
    omega11(4, 5, 1) = 1.6792705E-01;
    omega11(4, 5, 2) = -1.4308628E+00;
    omega11(4, 5, 3) = 1.6628859E+03;
    omega11(4, 6, 0) = -1.9605234E-02;
    omega11(4, 6, 1) = 5.5570872E-01;
    omega11(4, 6, 2) = -5.4285702E+00;
    omega11(4, 6, 3) = 1.3574446E+09;
    // O
    omega11(5, 0, 0) = 9.9865506E-03;
    omega11(5, 0, 1) = -2.7407431E-01;
    omega11(5, 0, 2) = 2.6561032E+00;
    omega11(5, 0, 3) = 4.3080676E-04;
    omega11(5, 1, 0) = -2.7244269E-03;
    omega11(5, 1, 1) = 6.9587171E-02;
    omega11(5, 1, 2) = -7.9538667E-01;
    omega11(5, 1, 3) = 4.0673730E+02;
    omega11(5, 2, 0) = -4.8405803E-03;
    omega11(5, 2, 1) = 1.0297688E-01;
    omega11(5, 2, 2) = -9.6876576E-01;
    omega11(5, 2, 3) = 6.1629812E+02;
    omega11(5, 3, 0) = -1.0885815E-03;
    omega11(5, 3, 1) = 1.1883688E-02;
    omega11(5, 3, 2) = -2.1844909E-01;
    omega11(5, 3, 3) = 7.5512560E+01;
    omega11(5, 4, 0) = -7.8147689E-03;
    omega11(5, 4, 1) = 1.6792705E-01;
    omega11(5, 4, 2) = -1.4308628E+00;
    omega11(5, 4, 3) = 1.6628859E+03;
    omega11(5, 5, 0) = -6.4040535E-03;
    omega11(5, 5, 1) = 1.4629949E-01;
    omega11(5, 5, 2) = -1.3892121E+00;
    omega11(5, 5, 3) = 2.0903441E+03;
    omega11(5, 6, 0) = -1.6409054E-02;
    omega11(5, 6, 1) = 4.6352852E-01;
    omega11(5, 6, 2) = -4.5479735E+00;
    omega11(5, 6, 3) = 7.4250671E+07;
    // NO+
    omega11(6, 0, 0) = 1.0000000E+00;
    omega11(6, 0, 1) = 1.0000000E+00;
    omega11(6, 0, 2) = 1.0000000E+00;
    omega11(6, 0, 3) = 1.0000000E+00;
    omega11(6, 1, 0) = 0.0000000E+00;
    omega11(6, 1, 1) = 9.1205839E-02;
    omega11(6, 1, 2) = -1.8728231E+00;
    omega11(6, 1, 3) = 2.4432020E+05;
    omega11(6, 2, 0) = -3.7822765E-03;
    omega11(6, 2, 1) = 1.7967016E-01;
    omega11(6, 2, 2) = -2.5409098E+00;
    omega11(6, 2, 3) = 1.1840435E+06;
    omega11(6, 3, 0) = -8.1158474E-03;
    omega11(6, 3, 1) = 2.1474280E-01;
    omega11(6, 3, 2) = -2.0148450E+00;
    omega11(6, 3, 3) = 6.2986385E+04;
    omega11(6, 4, 0) = -1.9605234E-02;
    omega11(6, 4, 1) = 5.5570872E-01;
    omega11(6, 4, 2) = -5.4285702E+00;
    omega11(6, 4, 3) = 1.3574446E+09;
    omega11(6, 5, 0) = -1.6409054E-02;
    omega11(6, 5, 1) = 4.6352852E-01;
    omega11(6, 5, 2) = -4.5479735E+00;
    omega11(6, 5, 3) = 7.4250671E+07;
    omega11(6, 6, 0) = -1.000000E+00;
    omega11(6, 6, 1) = -1.000000E+00;
    omega11(6, 6, 2) = -1.000000E+00;
    omega11(6, 6, 3) = -1.000000E+00;

    // Omega^(2,2) ----------------------
    omega22(0, 0, 0) = -1.000000E+00;
    omega22(0, 0, 1) = -1.000000E+00;
    omega22(0, 0, 2) = -1.000000E+00;
    omega22(0, 0, 3) = -1.000000E+00;
    omega22(0, 1, 0) = -4.2254948E-03;
    omega22(0, 1, 1) = -5.2965163E-02;
    omega22(0, 1, 2) = 1.9157708E+00;
    omega22(0, 1, 3) = 6.3263309E-04;
    omega22(0, 2, 0) = 9.6744867E-03;
    omega22(0, 2, 1) = -3.3759583E-01;
    omega22(0, 2, 2) = 3.7952121E+00;
    omega22(0, 2, 3) = 6.8468036E-06;
    omega22(0, 3, 0) = 0.0000000E+00;
    omega22(0, 3, 1) = 5.4444485E-02;
    omega22(0, 3, 2) = -1.2854128E+00;
    omega22(0, 3, 3) = 1.3857556E+04;
    omega22(0, 4, 0) = -1.0903638E-01;
    omega22(0, 4, 1) = 2.8678381E+00;
    omega22(0, 4, 2) = -2.5297550E+01;
    omega22(0, 4, 3) = 3.4838798E+33;
    omega22(0, 5, 0) = -1.7924100E-02;
    omega22(0, 5, 1) = 4.0402656E-01;
    omega22(0, 5, 2) = -2.6712374E+00;
    omega22(0, 5, 3) = 4.1447669E+02;
    omega22(0, 6, 0) = 1.0000000E+00;
    omega22(0, 6, 1) = 1.0000000E+00;
    omega22(0, 6, 2) = 1.0000000E+00;
    omega22(0, 6, 3) = 1.0000000E+00;
    // N2
    omega22(1, 0, 0) = -4.2254948E-03;
    omega22(1, 0, 1) = -5.2965163E-02;
    omega22(1, 0, 2) = 1.9157708E+00;
    omega22(1, 0, 3) = 6.3263309E-04;
    omega22(1, 1, 0) = -7.6303990E-03;
    omega22(1, 1, 1) = 1.6878089E-01;
    omega22(1, 1, 2) = -1.4004234E+00;
    omega22(1, 1, 3) = 2.1427708E+03;
    omega22(1, 2, 0) = -8.0457321E-03;
    omega22(1, 2, 1) = 1.9228905E-01;
    omega22(1, 2, 2) = -1.7102854E+00;
    omega22(1, 2, 3) = 5.2213857E+03;
    omega22(1, 3, 0) = -6.8237776E-03;
    omega22(1, 3, 1) = 1.4360616E-01;
    omega22(1, 3, 2) = -1.1922240E+00;
    omega22(1, 3, 3) = 1.2433086E+03;
    omega22(1, 4, 0) = -8.3493693E-03;
    omega22(1, 4, 1) = 1.7808911E-01;
    omega22(1, 4, 2) = -1.4466155E+00;
    omega22(1, 4, 3) = 1.9324210E+03;
    omega22(1, 5, 0) = -8.3110691E-03;
    omega22(1, 5, 1) = 1.9617877E-01;
    omega22(1, 5, 2) = -1.7205427E+00;
    omega22(1, 5, 3) = 4.0812829E+03;
    omega22(1, 6, 0) = 0.0000000E+00;
    omega22(1, 6, 1) = 8.5112236E-02;
    omega22(1, 6, 2) = -1.7460044E+00;
    omega22(1, 6, 3) = 1.4498969E+05;
    // O2
    omega22(2, 0, 0) = 9.6744867E-03;
    omega22(2, 0, 1) = -3.3759583E-01;
    omega22(2, 0, 2) = 3.7952121E+00;
    omega22(2, 0, 3) = 6.8468036E-06;
    omega22(2, 1, 0) = -8.0457321E-03;
    omega22(2, 1, 1) = 1.9228905E-01;
    omega22(2, 1, 2) = -1.7102854E+00;
    omega22(2, 1, 3) = 5.2213857E+03;
    omega22(2, 2, 0) = -6.2931612E-03;
    omega22(2, 2, 1) = 1.4624645E-01;
    omega22(2, 2, 2) = -1.3006927E+00;
    omega22(2, 2, 3) = 1.8066892E+03;
    omega22(2, 3, 0) = -6.8508672E-03;
    omega22(2, 3, 1) = 1.5524564E-01;
    omega22(2, 3, 2) = -1.3479583E+00;
    omega22(2, 3, 3) = 2.0037890E+03;
    omega22(2, 4, 0) = -1.0608832E-03;
    omega22(2, 4, 1) = 1.1782595E-02;
    omega22(2, 4, 2) = -2.1246301E-01;
    omega22(2, 4, 3) = 8.4561598E+01;
    omega22(2, 5, 0) = -3.7969686E-03;
    omega22(2, 5, 1) = 7.6789981E-02;
    omega22(2, 5, 2) = -7.3056809E-01;
    omega22(2, 5, 3) = 3.3958171E+02;
    omega22(2, 6, 0) = 0.0000000E+00;
    omega22(2, 6, 1) = 8.4737359E-02;
    omega22(2, 6, 2) = -1.7290488E+00;
    omega22(2, 6, 3) = 1.2485194E+05;
    // NO
    omega22(3, 0, 0) = 0.0000000E+00;
    omega22(0, 3, 1) = 5.4444485E-02;
    omega22(0, 3, 2) = -1.2854128E+00;
    omega22(0, 3, 3) = 1.3857556E+04;
    omega22(3, 1, 0) = -6.8237776E-03;
    omega22(3, 1, 1) = 1.4360616E-01;
    omega22(3, 1, 2) = -1.1922240E+00;
    omega22(3, 1, 3) = 1.2433086E+03;
    omega22(3, 2, 0) = -6.8508672E-03;
    omega22(3, 2, 1) = 1.5524564E-01;
    omega22(3, 2, 2) = -1.3479583E+00;
    omega22(3, 2, 3) = 2.0037890E+03;
    omega22(3, 3, 0) = -7.4942466E-03;
    omega22(3, 3, 1) = 1.6626193E-01;
    omega22(3, 3, 2) = -1.4107027E+00;
    omega22(3, 3, 3) = 2.3097604E+03;
    omega22(3, 4, 0) = -1.4719259E-03;
    omega22(3, 4, 1) = 1.8446968E-02;
    omega22(3, 4, 2) = -2.6460411E-01;
    omega22(3, 4, 3) = 1.0911124E+02;
    omega22(3, 5, 0) = -1.0066279E-03;
    omega22(3, 5, 1) = 1.1029264E-02;
    omega22(3, 5, 2) = -2.0671266E-01;
    omega22(3, 5, 3) = 8.2644384E+01;
    omega22(3, 6, 0) = 1.1055777E-02;
    omega22(3, 6, 1) = -1.6621846E-01;
    omega22(3, 6, 2) = 1.4372166E-01;
    omega22(3, 6, 3) = 1.3182061E+03;
    // N
    omega22(4, 0, 0) = -1.0903638E-01;
    omega22(4, 0, 1) = 2.8678381E+00;
    omega22(4, 0, 2) = -2.5297550E+01;
    omega22(4, 0, 3) = 3.4838798E+33;
    omega22(4, 1, 0) = -8.3493693E-03;
    omega22(4, 1, 1) = 1.7808911E-01;
    omega22(4, 1, 2) = -1.4466155E+00;
    omega22(4, 1, 3) = 1.9324210E+03;
    omega22(4, 2, 0) = -1.0608832E-03;
    omega22(4, 2, 1) = 1.1782595E-02;
    omega22(4, 2, 2) = -2.1246301E-01;
    omega22(4, 2, 3) = 8.4561598E+01;
    omega22(4, 3, 0) = -1.4719259E-03;
    omega22(4, 3, 1) = 1.8446968E-02;
    omega22(4, 3, 2) = -2.6460411E-01;
    omega22(4, 3, 3) = 1.0911124E+02;
    omega22(4, 4, 0) = -7.7439615E-03;
    omega22(4, 4, 1) = 1.7129007E-01;
    omega22(4, 4, 2) = -1.4809088E+00;
    omega22(4, 4, 3) = 2.1284951E+03;
    omega22(4, 5, 0) = -5.0478143E-03;
    omega22(4, 5, 1) = 1.0236186E-01;
    omega22(4, 5, 2) = -9.0058935E-01;
    omega22(4, 5, 3) = 4.4472565E+02;
    omega22(4, 6, 0) = -2.1009546E-02;
    omega22(4, 6, 1) = 5.8910426E-01;
    omega22(4, 6, 2) = -5.6681361E+00;
    omega22(4, 6, 3) = 2.4486594E+09;
    // O
    omega22(5, 0, 0) = -1.7924100E-02;
    omega22(5, 0, 1) = 4.0402656E-01;
    omega22(5, 0, 2) = -2.6712374E+00;
    omega22(5, 0, 3) = 4.1447669E+02;
    omega22(5, 1, 0) = -8.3110691E-03;
    omega22(5, 1, 1) = 1.9617877E-01;
    omega22(5, 1, 2) = -1.7205427E+00;
    omega22(5, 1, 3) = 4.0812829E+03;
    omega22(5, 2, 0) = -3.7969686E-03;
    omega22(5, 2, 1) = 7.6789981E-02;
    omega22(5, 2, 2) = -7.3056809E-01;
    omega22(5, 2, 3) = 3.3958171E+02;
    omega22(5, 3, 0) = -1.0066279E-03;
    omega22(5, 3, 1) = 1.1029264E-02;
    omega22(5, 3, 2) = -2.0671266E-01;
    omega22(5, 3, 3) = 8.2644384E+01;
    omega22(5, 4, 0) = -5.0478143E-03;
    omega22(5, 4, 1) = 1.0236186E-01;
    omega22(5, 4, 2) = -9.0058935E-01;
    omega22(5, 4, 3) = 4.4472565E+02;
    omega22(5, 5, 0) = -4.2451096E-03;
    omega22(5, 5, 1) = 9.6820337E-02;
    omega22(5, 5, 2) = -9.9770795E-01;
    omega22(5, 5, 3) = 8.3320644E+02;
    omega22(5, 6, 0) = -1.5315132E-02;
    omega22(5, 6, 1) = 4.3541627E-01;
    omega22(5, 6, 2) = -4.2864279E+00;
    omega22(5, 6, 3) = 3.5125207E+07;
    // NO+
    omega22(6, 0, 0) = 1.0000000E+00;
    omega22(6, 0, 1) = 1.0000000E+00;
    omega22(6, 0, 2) = 1.0000000E+00;
    omega22(6, 0, 3) = 1.0000000E+00;
    omega22(6, 1, 0) = 0.0000000E+00;
    omega22(6, 1, 1) = 8.5112236E-02;
    omega22(6, 1, 2) = -1.7460044E+00;
    omega22(6, 1, 3) = 1.4498969E+05;
    omega22(6, 2, 0) = 0.0000000E+00;
    omega22(6, 2, 1) = 8.4737359E-02;
    omega22(6, 2, 2) = -1.7290488E+00;
    omega22(6, 2, 3) = 1.2485194E+05;
    omega22(6, 3, 0) = 1.1055777E-02;
    omega22(6, 3, 1) = -1.6621846E-01;
    omega22(6, 3, 2) = 1.4372166E-01;
    omega22(6, 3, 3) = 1.3182061E+03;
    omega22(6, 4, 0) = -2.1009546E-02;
    omega22(6, 4, 1) = 5.8910426E-01;
    omega22(6, 4, 2) = -5.6681361E+00;
    omega22(6, 4, 3) = 2.4486594E+09;
    omega22(6, 5, 0) = -1.5315132E-02;
    omega22(6, 5, 1) = 4.3541627E-01;
    omega22(6, 5, 2) = -4.2864279E+00;
    omega22(6, 5, 3) = 3.5125207E+07;
    omega22(6, 6, 0) = -1.000000E+00;
    omega22(6, 6, 1) = -1.000000E+00;
    omega22(6, 6, 2) = -1.000000E+00;
    omega22(6, 6, 3) = -1.000000E+00;

    // Creation/Destruction (+1/-1), Index of monoatomic reactants
    // Monoatomic species (N,O) recombine into diaatomic (N2, O2)
    catRecombTable(0, 0) = 0;
    catRecombTable(0, 1) = 1;
    catRecombTable(1, 0) = 1;
    catRecombTable(1, 1) = 4;
    catRecombTable(2, 0) = 1;
    catRecombTable(2, 1) = 5;
    catRecombTable(3, 0) = 0;
    catRecombTable(3, 1) = 1;
    catRecombTable(4, 0) = -1;
    catRecombTable(4, 1) = 4;
    catRecombTable(5, 0) = -1;
    catRecombTable(5, 1) = 5;
    catRecombTable(6, 0) = 0;
    catRecombTable(6, 1) = 1;

    /*--- Values for Sutherland's formula. ---*/
    if (viscous) {
      // F.M. White, Viscous Fluid Flow, 3rd ed., McGraw-Hill, 2006.
      kRef[0] = 0.0241;
      muRef[0] = 1.716E-5;
      smRef[0] = 111.0;
      skRef[0] = 194.0;
    }
  }

  if (ionization) {
    nHeavy = nSpecies - 1;
    nEl = 1;
  } else {
    nHeavy = nSpecies;
    nEl = 0;
  }
}

CSU2TCLib::~CSU2TCLib() = default;

void CSU2TCLib::SetTDStateRhosTTv(vector<su2double>& valRhos, su2double valTemperature, su2double temperatureVe) {
  rhos = valRhos;
  t = valTemperature;
  tve = temperatureVe;

  density = 0.0;
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) density += rhos[iSpecies];

  pressure = ComputePressure();
}

vector<su2double>& CSU2TCLib::GetSpeciesCvTraRot() {
  if (ionization) cvtrs[0] = 0.0;

  for (iSpecies = nEl; iSpecies < nHeavy; iSpecies++)
    cvtrs[iSpecies] = (3.0 / 2.0 + rotationModes[iSpecies] / 2.0) * ru / molarMass[iSpecies];

  return cvtrs;
}

vector<su2double>& CSU2TCLib::ComputeSpeciesCvVibEle(su2double valT) {
  su2double thoTve, exptv, num, num2, num3, denom, cvvs, cves;
  unsigned short iElectron = 0;

  /*--- Loop through species ---*/
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    /*--- If requesting electron specific heat ---*/
    if (ionization && iSpecies == iElectron) {
      cvvs = 0.0;
      cves = 3.0 / 2.0 * ru / molarMass[iSpecies];
    }

    /*--- Heavy particle specific heat ---*/
    else {
      /*--- Vibrational energy ---*/
      if (charVibTemp[iSpecies] != 0.0) {
        thoTve = charVibTemp[iSpecies] / valT;
        exptv = exp(charVibTemp[iSpecies] / valT);
        cvvs = ru / molarMass[iSpecies] * thoTve * thoTve * exptv / ((exptv - 1.0) * (exptv - 1.0));
      } else {
        cvvs = 0.0;
      }

      /*--- Electronic energy ---*/
      if (nElStates[iSpecies] != 0) {
        num = 0.0;
        num2 = 0.0;
        denom = elDegeneracy[iSpecies][0] * exp(-charElTemp[iSpecies][0] / valT);
        num3 = elDegeneracy[iSpecies][0] * (charElTemp[iSpecies][0] / (valT * valT)) *
               exp(-charElTemp[iSpecies][0] / valT);
        for (iEl = 1; iEl < nElStates[iSpecies]; iEl++) {
          thoTve = charElTemp[iSpecies][iEl] / valT;
          exptv = exp(-charElTemp[iSpecies][iEl] / valT);

          num += elDegeneracy[iSpecies][iEl] * charElTemp[iSpecies][iEl] * exptv;
          denom += elDegeneracy[iSpecies][iEl] * exptv;
          num2 += elDegeneracy[iSpecies][iEl] * (thoTve * thoTve) * exptv;
          num3 += elDegeneracy[iSpecies][iEl] * thoTve / valT * exptv;
        }
        cves = ru / molarMass[iSpecies] * (num2 / denom - num * num3 / (denom * denom));
      } else {
        cves = 0.0;
      }
    }

    cvves[iSpecies] = cvvs + cves;
  }

  return cvves;
}

vector<su2double>& CSU2TCLib::ComputeMixtureEnergies() {
  su2double ev, ee, ef, num;

  su2double rhoEmix = 0.0;
  su2double rhoEve = 0.0;
  su2double denom = 0.0;

  // Electrons
  for (iSpecies = 0; iSpecies < nEl; iSpecies++) {
    // Species formation energy
    ef = enthalpyFormation[iSpecies] - ru / molarMass[iSpecies] * refTemperature[iSpecies];

    // Electron t-r mode contributes to mixture vib-el energy
    rhoEve += rhos[iSpecies] * ((3.0 / 2.0) * ru / molarMass[iSpecies] * (tve - refTemperature[iSpecies]));
  }

  for (iSpecies = nEl; iSpecies < nSpecies; iSpecies++) {
    // Species formation energy
    ef = enthalpyFormation[iSpecies] - ru / molarMass[iSpecies] * refTemperature[iSpecies];

    // Species vibrational energy
    if (charVibTemp[iSpecies] != 0.0)
      ev = ru / molarMass[iSpecies] * charVibTemp[iSpecies] / (exp(charVibTemp[iSpecies] / tve) - 1.0);
    else
      ev = 0.0;

    // Species electronic energy
    num = 0.0;
    denom = elDegeneracy(iSpecies, 0) * exp(-charElTemp(iSpecies, 0) / tve);
    for (iEl = 1; iEl < nElStates[iSpecies]; iEl++) {
      num += elDegeneracy(iSpecies, iEl) * charElTemp(iSpecies, iEl) * exp(-charElTemp(iSpecies, iEl) / tve);
      denom += elDegeneracy(iSpecies, iEl) * exp(-charElTemp(iSpecies, iEl) / tve);
    }
    ee = ru / molarMass[iSpecies] * (num / denom);

    // Mixture total energy
    rhoEmix += rhos[iSpecies] * ((3.0 / 2.0 + rotationModes[iSpecies] / 2.0) * ru / molarMass[iSpecies] *
                                     (t - refTemperature[iSpecies]) +
                                 ev + ee + ef);

    // Mixture vibrational-electronic energy
    rhoEve += rhos[iSpecies] * (ev + ee);
  }

  energies[0] = rhoEmix / density;
  energies[1] = rhoEve / density;

  return energies;
}

vector<su2double>& CSU2TCLib::ComputeSpeciesEve(su2double valT, bool vibeOnly) {
  su2double ev, eel, ef, num, denom;
  unsigned short iElectron = 0;

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    /*--- Electron species energy ---*/
    if (ionization && (iSpecies == iElectron)) {
      /*--- Calculate formation energy ---*/
      ef = enthalpyFormation[iSpecies] - ru / molarMass[iSpecies] * refTemperature[iSpecies];

      /*--- Electron t-r mode contributes to mixture vib-el energy ---*/
      eel = (3.0 / 2.0) * ru / molarMass[iSpecies] * (valT - refTemperature[iSpecies]) + ef;
      ev = 0.0;
    }
    /*--- Heavy particle energy ---*/
    else {
      /*--- Calculate vibrational energy (harmonic-oscillator model) ---*/
      if (charVibTemp[iSpecies] != 0.0)
        ev = ru / molarMass[iSpecies] * charVibTemp[iSpecies] / (exp(charVibTemp[iSpecies] / valT) - 1.0);
      else
        ev = 0.0;

      /*--- Calculate electronic energy ---*/
      num = 0.0;
      denom = elDegeneracy[iSpecies][0] * exp(-charElTemp[iSpecies][0] / valT);
      for (iEl = 1; iEl < nElStates[iSpecies]; iEl++) {
        num += elDegeneracy[iSpecies][iEl] * charElTemp[iSpecies][iEl] * exp(-charElTemp[iSpecies][iEl] / valT);
        denom += elDegeneracy[iSpecies][iEl] * exp(-charElTemp[iSpecies][iEl] / valT);
      }
      eel = ru / molarMass[iSpecies] * (num / denom);
    }
    if (vibeOnly) {
      eves[iSpecies] = ev;
    } else {
      eves[iSpecies] = ev + eel;
    }
  }

  return eves;
}

vector<su2double>& CSU2TCLib::ComputeNetProductionRates(bool implicit, const su2double* v, const su2double* eve,
                                                        const su2double* cvve, const su2double* dTdU,
                                                        const su2double* dTvedU, su2double** jacobian) {
  /*---                          ---*/
  /*--- Nonequilibrium chemistry ---*/
  /*---                          ---*/

  /*--- Initialize variables ---*/
  unsigned short ii, iReaction;
  ws.resize(nSpecies, 0.0);
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) ws[iSpecies] = 0.0;

  /*--- Define artificial chemistry parameters ---*/
  // Note: These parameters artificially increase the rate-controlling reaction
  //       temperature.  This relaxes some of the stiffness in the chemistry
  //       source term.
  const su2double valTMin = 800.0;
  const su2double epsilon = 80;

  /*--- Define preferential dissociation coefficient ---*/
  // alpha = 0.3; //TODO: make this a config option?

  /*--- Loop over all reactions ---*/
  for (iReaction = 0; iReaction < nReactions; iReaction++) {
    /*--- Determine the rate-controlling temperature ---*/
    af = tcfA[iReaction];
    bf = tcfB[iReaction];
    ab = tcbA[iReaction];
    bb = tcbB[iReaction];
    trxnf = pow(t, af) * pow(tve, bf);
    trxnb = pow(t, ab) * pow(tve, bb);

    /*--- Calculate the modified temperature ---*/
    thf = 0.5 * (trxnf + valTMin + sqrt((trxnf - valTMin) * (trxnf - valTMin) + epsilon * epsilon));
    thb = 0.5 * (trxnb + valTMin + sqrt((trxnb - valTMin) * (trxnb - valTMin) + epsilon * epsilon));

    /*--- Get the keq & Arrhenius coefficients ---*/
    ComputeKeqConstants(iReaction);

    /*--- Calculate keq ---*/
    const su2double keq =
        exp(a[0] * (thb / 1E4) + a[1] + a[2] * log(1E4 / thb) + a[3] * (1E4 / thb) + a[4] * (1E4 / thb) * (1E4 / thb));

    /*--- Calculate rate coefficients ---*/
    kf = arrheniusCoefficient[iReaction] * exp(arrheniusEta[iReaction] * log(thf)) *
         exp(-arrheniusTheta[iReaction] / thf);
    kfb = arrheniusCoefficient[iReaction] * exp(arrheniusEta[iReaction] * log(thb)) *
          exp(-arrheniusTheta[iReaction] / thb);
    kb = kfb / keq;

    /*--- Determine production & destruction of each species ---*/
    fwdRxn = 1.0;
    bkwRxn = 1.0;
    for (ii = 0; ii < 3; ii++) {
      /*--- Reactants ---*/
      iSpecies = reactions(iReaction, 0, ii);
      if (iSpecies != nSpecies) fwdRxn *= 0.001 * rhos[iSpecies] / molarMass[iSpecies];

      /*--- Products ---*/
      jSpecies = reactions(iReaction, 1, ii);
      if (jSpecies != nSpecies) {
        bkwRxn *= 0.001 * rhos[jSpecies] / molarMass[jSpecies];
      }
    }

    fwdRxn = 1000.0 * kf * fwdRxn;
    bkwRxn = 1000.0 * kb * bkwRxn;

    for (ii = 0; ii < 3; ii++) {
      /*--- Products ---*/
      iSpecies = reactions(iReaction, 1, ii);
      if (iSpecies != nSpecies) ws[iSpecies] += molarMass[iSpecies] * (fwdRxn - bkwRxn);

      /*--- Reactants ---*/
      iSpecies = reactions(iReaction, 0, ii);
      if (iSpecies != nSpecies) ws[iSpecies] -= molarMass[iSpecies] * (fwdRxn - bkwRxn);
    }

    if (implicit) {
      ChemistryJacobian(iReaction, v, eve, cvve, dTdU, dTvedU, jacobian);
    }
  }  // iReaction

  return ws;
}

void CSU2TCLib::ChemistryJacobian(unsigned short iReaction, const su2double* v, const su2double* eve,
                                  const su2double* cvve, const su2double* dTdU, const su2double* dTvedU,
                                  su2double** jacobian) {
  unsigned short ii, iVar, jVar, iSpecies;
  unsigned short nEve = nSpecies + nDim + 1;
  unsigned short nVar = nSpecies + nDim + 2;

  su2double valTMin = 800.0;
  su2double epsilon = 80;

  /*--- Initializing derivative variables ---*/
  dkf.resize(nVar, 0.0);
  dkb.resize(nVar, 0.0);
  dRfok.resize(nVar, 0.0);
  dRbok.resize(nVar, 0.0);
  alphak.resize(nSpecies, 0);
  betak.resize(nSpecies, 0);

  for (iVar = 0; iVar < nVar; iVar++) {
    dkf[iVar] = 0.0;
    dRfok[iVar] = 0.0;
    dkb[iVar] = 0.0;
    dRbok[iVar] = 0.0;
  }

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    alphak[iSpecies] = 0;
    betak[iSpecies] = 0;
  }

  /*--- Extract additional Arrhenius information ---*/
  su2double eta = arrheniusEta[iReaction];
  su2double theta = arrheniusTheta[iReaction];

  /*--- Derivative of modified temperature wrt Trxnf ---*/
  dThf = 0.5 * (1.0 + (trxnf - valTMin) / sqrt((trxnf - valTMin) * (trxnf - valTMin) + epsilon * epsilon));
  dThb = 0.5 * (1.0 + (trxnb - valTMin) / sqrt((trxnb - valTMin) * (trxnb - valTMin) + epsilon * epsilon));

  /*--- Fwd rate coefficient derivatives ---*/
  coeff = kf * (eta / thf + theta / (thf * thf)) * dThf;
  for (iVar = 0; iVar < nVar; iVar++) {
    dkf[iVar] = coeff * (af * trxnf / t * dTdU[iVar] + bf * trxnf / tve * dTvedU[iVar]);
  }

  /*--- Bkwd rate coefficient derivatives ---*/
  coeff = kb * (eta / thb + theta / (thb * thb)) * dThb;
  for (iVar = 0; iVar < nVar; iVar++) {
    dkb[iVar] = coeff * (ab * trxnb / t * dTdU[iVar] + bb * trxnb / tve * dTvedU[iVar]) -
                kb * ((a[0] * thb / 1E4 - a[2] - a[3] * 1E4 / thb - 2 * a[4] * (1E4 / thb) * (1E4 / thb)) / thb) *
                    dThb * (ab * trxnb / t * dTdU[iVar] + bb * trxnb / tve * dTvedU[iVar]);
  }

  /*--- Rxn rate derivatives ---*/
  for (ii = 0; ii < 3; ii++) {
    /*--- Products ---*/
    iSpecies = reactions(iReaction, 1, ii);
    if (iSpecies != nSpecies) betak[iSpecies]++;

    /*--- Reactants ---*/
    iSpecies = reactions(iReaction, 0, ii);
    if (iSpecies != nSpecies) alphak[iSpecies]++;
  }

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    // Fwd
    dRfok[iSpecies] = 0.001 * alphak[iSpecies] / molarMass[iSpecies] *
                      pow(0.001 * rhos[iSpecies] / molarMass[iSpecies], max(0, alphak[iSpecies] - 1));

    for (jSpecies = 0; jSpecies < nSpecies; jSpecies++)
      if (jSpecies != iSpecies) dRfok[iSpecies] *= pow(0.001 * rhos[jSpecies] / molarMass[jSpecies], alphak[jSpecies]);
    dRfok[iSpecies] *= 1000.0;

    // Bkw
    dRbok[iSpecies] = 0.001 * betak[iSpecies] / molarMass[iSpecies] *
                      pow(0.001 * rhos[iSpecies] / molarMass[iSpecies], max(0, betak[iSpecies] - 1));

    for (jSpecies = 0; jSpecies < nSpecies; jSpecies++)
      if (jSpecies != iSpecies) dRbok[iSpecies] *= pow(0.001 * rhos[jSpecies] / molarMass[jSpecies], betak[jSpecies]);
    dRbok[iSpecies] *= 1000.0;
  }

  for (ii = 0; ii < 3; ii++) {
    /*--- Products ---*/
    iSpecies = reactions(iReaction, 1, ii);
    if (iSpecies != nSpecies) {
      for (iVar = 0; iVar < nVar; iVar++) {
        jacobian[iSpecies][iVar] +=
            molarMass[iSpecies] * (dkf[iVar] * (fwdRxn / kf) + kf * dRfok[iVar] - dkb[iVar] * (bkwRxn / kb) -
                                   kb * dRbok[iVar]);  // TODO * Volume;
        jacobian[nEve][iVar] +=
            molarMass[iSpecies] *
            (dkf[iVar] * (fwdRxn / kf) + kf * dRfok[iVar] - dkb[iVar] * (bkwRxn / kb) - kb * dRbok[iVar]) *
            eve[iSpecies];  // TODO * Volume;
      }

      for (jVar = 0; jVar < nVar; jVar++) {
        jacobian[nEve][jVar] +=
            molarMass[iSpecies] * (fwdRxn - bkwRxn) * cvve[iSpecies] * dTvedU[jVar];  // TODO * Volume;
      }
    }

    /*--- Reactants ---*/
    iSpecies = reactions(iReaction, 0, ii);
    if (iSpecies != nSpecies) {
      for (iVar = 0; iVar < nVar; iVar++) {
        jacobian[iSpecies][iVar] -=
            molarMass[iSpecies] * (dkf[iVar] * (fwdRxn / kf) + kf * dRfok[iVar] - dkb[iVar] * (bkwRxn / kb) -
                                   kb * dRbok[iVar]);  // TODO * Volume;
        jacobian[nEve][iVar] -=
            molarMass[iSpecies] *
            (dkf[iVar] * (fwdRxn / kf) + kf * dRfok[iVar] - dkb[iVar] * (bkwRxn / kb) - kb * dRbok[iVar]) *
            eve[iSpecies];  // TODO * Volume;
      }

      for (jVar = 0; jVar < nVar; jVar++) {
        jacobian[nEve][jVar] -=
            molarMass[iSpecies] * (fwdRxn - bkwRxn) * cvve[iSpecies] * dTvedU[jVar];  // TODO * Volume;
      }
    }
  }  // ii
}

void CSU2TCLib::ComputeKeqConstants(unsigned short reaction) {
  unsigned short ii;

  /*--- Acquire database constants from CConfig ---*/
  GetChemistryEquilConstants(reaction);

  /*--- Calculate mixture number density ---*/
  su2double n = 0.0;
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    n += rhos[iSpecies] / molarMass[iSpecies] * AVOGAD_CONSTANT;
  }

  /*--- Convert number density from 1/m^3 to 1/cm^3 for table look-up ---*/
  n = n * (1E-6);

  /*--- Determine table index based on mixture n ---*/
  unsigned short tblOffset = 14;
  unsigned short pwr = floor(log10(n));

  /*--- Bound the interpolation to table limit values ---*/
  unsigned short iIndex = int(pwr) - tblOffset;
  if (iIndex <= 0) {
    for (ii = 0; ii < 5; ii++) a[ii] = rxnConstantTable(0, ii);
    return;
  }
  if (iIndex >= 5) {
    for (ii = 0; ii < 5; ii++) a[ii] = rxnConstantTable(5, ii);
    return;
  }

  /*--- Calculate interpolation denominator terms avoiding pow() ---*/
  su2double tmp1 = 1.0;
  su2double tmp2 = 1.0;
  for (ii = 0; ii < pwr; ii++) {
    tmp1 *= 10.0;
    tmp2 *= 10.0;
  }
  tmp2 *= 10.0;

  /*--- Interpolate ---*/
  for (ii = 0; ii < 5; ii++) {
    a[ii] = (rxnConstantTable(iIndex + 1, ii) - rxnConstantTable(iIndex, ii)) / (tmp2 - tmp1) * (n - tmp1) +
            rxnConstantTable(iIndex, ii);
  }
}

su2double CSU2TCLib::ComputeEveSourceTerm() {
  /*---                                                                    ---*/
  /*--- Trans.-rot. & vibrational energy exchange via inelastic collisions ---*/
  /*---                                                                    ---*/
  // Note: Electronic energy not implemented
  // Note: Landau-Teller formulation
  // Note: Millikan & White relaxation time (requires P in Atm.)
  // Note: Park limiting cross section

  su2activematrix valMu;
  vector<su2double> molarFrac;

  molarFrac.resize(nSpecies, 0.0);
  valMu.resize(nSpecies, nSpecies) = su2double(0.0);

  su2double omegaVT = 0.0;
  su2double omegaCV = 0.0;

  /*--- Calculate mole fractions ---*/
  su2double n = 0.0;
  su2double conc = 0.0;
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    conc += rhos[iSpecies] / molarMass[iSpecies];
    n += rhos[iSpecies] / molarMass[iSpecies] * AVOGAD_CONSTANT;
  }

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++)
    molarFrac[iSpecies] = (rhos[iSpecies] / molarMass[iSpecies]) / conc;

  /*--- Compute Eve and Eve* ---*/
  eveEq = ComputeSpeciesEve(t, true);
  eve = ComputeSpeciesEve(tve, true);

  /*--- Loop over species to calculate source term --*/
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    /*--- Millikan & White relaxation time ---*/
    su2double num = 0.0;
    su2double denom = 0.0;
    for (jSpecies = 0; jSpecies < nSpecies; jSpecies++) {
      valMu(iSpecies, jSpecies) =
          molarMass[iSpecies] * molarMass[jSpecies] / (molarMass[iSpecies] + molarMass[jSpecies]);
      const su2double aSr = 1.16 * 1E-3 * sqrt(valMu(iSpecies, jSpecies)) * pow(charVibTemp[iSpecies], 4.0 / 3.0);
      const su2double bSr = 0.015 * pow(valMu(iSpecies, jSpecies), 0.25);
      const su2double tauSr = 101325.0 / pressure * exp(aSr * (pow(t, -1.0 / 3.0) - bSr) - 18.42);

      num += molarFrac[jSpecies];
      denom += molarFrac[jSpecies] / tauSr;
    }

    const su2double tauMW = num / denom;

    /*--- Park limiting cross section ---*/
    const su2double cs = sqrt((8.0 * ru * t) / (PI_NUMBER * molarMass[iSpecies]));
    const su2double sigS = 3E-21 * (2.5E9) / (t * t);

    const su2double tauP = 1 / (sigS * cs * n);

    /*--- Species relaxation time ---*/
    taus[iSpecies] = tauMW + tauP;

    /*--- Add species contribution to residual ---*/
    omegaVT += rhos[iSpecies] * (eveEq[iSpecies] - eve[iSpecies]) / taus[iSpecies];
  }

  /*--- Vibrational energy change due to chemical reactions ---*/
  if (!frozen) {
    for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) omegaCV += ws[iSpecies] * eve[iSpecies];
  }

  omega = omegaVT + omegaCV;

  return omega;
}

void CSU2TCLib::GetEveSourceTermJacobian(const su2double* v, const su2double* eve, const su2double* cvve,
                                         const su2double* dTdU, const su2double* dTvedU, su2double** jacobian) {
  unsigned short iVar;
  unsigned short nEv = nSpecies + nDim + 1;
  unsigned short nVar = nSpecies + nDim + 2;

  /*--- Compute Cvvs ---*/
  const auto& valCvveEq = ComputeSpeciesCvVibEle(t);

  /*--- Loop through species ---*/
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    for (iVar = 0; iVar < nVar; iVar++) {
      jacobian[nEv][iVar] += rhos[iSpecies] / taus[iSpecies] *
                             (valCvveEq[iSpecies] * dTdU[iVar] - cvve[iSpecies] * dTvedU[iVar]);  // TODO*Volume;
    }
  }

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++)
    jacobian[nEv][iSpecies] += (eveEq[iSpecies] - eve[iSpecies]) / taus[iSpecies];  // TODO *Volume;
}

vector<su2double>& CSU2TCLib::ComputeSpeciesEnthalpy(su2double valT, su2double valTve, su2double* valEves) {
  vector<su2double> valCvtrs;
  // TODO: ADD Electrons?
  valCvtrs = GetSpeciesCvTraRot();

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    eves[iSpecies] = valEves[iSpecies];
    hs[iSpecies] =
        ru / molarMass[iSpecies] * valT + valCvtrs[iSpecies] * valT + enthalpyFormation[iSpecies] + eves[iSpecies];
  }

  return hs;
}

vector<su2double>& CSU2TCLib::GetDiffusionCoeff() {
  if (kindTransCoeffModel == TRANSCOEFFMODEL::WILKE) DiffusionCoeffWBE();
  if (kindTransCoeffModel == TRANSCOEFFMODEL::GUPTAYOS) DiffusionCoeffGY();
  if (kindTransCoeffModel == TRANSCOEFFMODEL::SUTHERLAND) DiffusionCoeffWBE();

  return diffusionCoeff;
}

su2double CSU2TCLib::GetViscosity() {
  if (kindTransCoeffModel == TRANSCOEFFMODEL::WILKE) ViscosityWBE();
  if (kindTransCoeffModel == TRANSCOEFFMODEL::GUPTAYOS) ViscosityGY();
  if (kindTransCoeffModel == TRANSCOEFFMODEL::SUTHERLAND) ViscositySuth();

  return mu;
}

vector<su2double>& CSU2TCLib::GetThermalConductivities() {
  if (kindTransCoeffModel == TRANSCOEFFMODEL::WILKE) ThermalConductivitiesWBE();
  if (kindTransCoeffModel == TRANSCOEFFMODEL::GUPTAYOS) ThermalConductivitiesGY();
  if (kindTransCoeffModel == TRANSCOEFFMODEL::SUTHERLAND) ThermalConductivitiesSuth();

  return thermalConductivities;
}

void CSU2TCLib::DiffusionCoeffWBE() {
  /*--- Calculate species mole fraction ---*/
  su2double conc = 0.0;
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    molarFracWBE[iSpecies] = rhos[iSpecies] / molarMass[iSpecies];
    conc += molarFracWBE[iSpecies];
  }
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) molarFracWBE[iSpecies] = molarFracWBE[iSpecies] / conc;

  /*--- Calculate mixture molar mass (kg/mol) ---*/
  // Note: Species molar masses stored as kg/kmol, need 1E-3 conversion
  su2double m = 0.0;
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) m += molarMass[iSpecies] * molarFracWBE[iSpecies];
  m = m * 1E-3;

  /*---+++                  +++---*/
  /*--- Diffusion coefficients ---*/
  /*---+++                  +++---*/
  /*--- Solve for binary diffusion coefficients ---*/
  // Note: valDij = Dji, so only loop through req'd indices
  // Note: Correlation requires kg/mol, hence 1E-3 conversion from kg/kmol
  su2activematrix valDij;
  valDij.resize(nSpecies, nSpecies) = su2double(0.0);

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    const su2double mi = molarMass[iSpecies] * 1E-3;
    for (jSpecies = iSpecies; jSpecies < nSpecies; jSpecies++) {
      const su2double mj = molarMass[jSpecies] * 1E-3;

      /*--- Calculate the Omega^(1,1)_ij collision cross section ---*/

      /*--- If collisions between electrons/ion, used Coloumb potentials ---*/
      bool coulomb = false;
      if (abs(omega11(iSpecies, jSpecies, 0)) == 1.0 && ionization) coulomb = true;

      // Used Tve for electron collisions
      const su2double tCol = (iSpecies == 0 && ionization) ? tve : t;

      /*--- Compute the collisional cross section (omega_ij) ---*/
      const su2double omegaIj = ComputeCollisionCrossSection(iSpecies, jSpecies, tCol, true, coulomb) / PI_NUMBER;

      /*--- Calculate and populate diffusion coefficients ---*/
      valDij(iSpecies, jSpecies) = 7.1613E-25 * m * sqrt(t * (1 / mi + 1 / mj)) / (density * omegaIj);
      valDij(jSpecies, iSpecies) = 7.1613E-25 * m * sqrt(t * (1 / mi + 1 / mj)) / (density * omegaIj);
    }
  }

  /*--- Calculate species-mixture diffusion coefficient --*/
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    diffusionCoeff[iSpecies] = 0.0;
    su2double denom = 0.0;
    for (jSpecies = 0; jSpecies < nSpecies; jSpecies++) {
      if (jSpecies != iSpecies) {
        denom += molarFracWBE[jSpecies] / valDij(iSpecies, jSpecies);
      }
    }

    if (nSpecies == 1)
      diffusionCoeff[0] = 0;
    else
      diffusionCoeff[iSpecies] = (1 - molarFracWBE[iSpecies]) / denom;
  }
}

void CSU2TCLib::ViscosityWBE() {
  /*--- Calculate species mole fraction ---*/
  su2double conc = 0.0;
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    molarFracWBE[iSpecies] = rhos[iSpecies] / molarMass[iSpecies];
    conc += molarFracWBE[iSpecies];
  }
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) molarFracWBE[iSpecies] = molarFracWBE[iSpecies] / conc;

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++)
    mus[iSpecies] =
        0.1 * exp((blottner[iSpecies][0] * log(t) + blottner[iSpecies][1]) * log(t) + blottner[iSpecies][2]);

  /*--- Determine species 'phi' value for Blottner model ---*/
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    phis[iSpecies] = 0.0;
    for (jSpecies = 0; jSpecies < nSpecies; jSpecies++) {
      const su2double tmp1 =
          1.0 + sqrt(mus[iSpecies] / mus[jSpecies]) * pow(molarMass[jSpecies] / molarMass[iSpecies], 0.25);
      const su2double tmp2 = sqrt(8.0 * (1.0 + molarMass[iSpecies] / molarMass[jSpecies]));
      phis[iSpecies] += molarFracWBE[jSpecies] * tmp1 * tmp1 / tmp2;
    }
  }

  /*--- Calculate mixture laminar viscosity ---*/
  mu = 0.0;
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    mu += molarFracWBE[iSpecies] * mus[iSpecies] / phis[iSpecies];
  }
}

void CSU2TCLib::ThermalConductivitiesWBE() {
  vector<su2double> ks, kves;

  ks.resize(nSpecies, 0.0);
  kves.resize(nSpecies, 0.0);

  cvves = ComputeSpeciesCvVibEle(tve);

  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    ks[iSpecies] = mus[iSpecies] * (15.0 / 4.0 + rotationModes[iSpecies] / 2.0) * ru / molarMass[iSpecies];
    kves[iSpecies] = mus[iSpecies] * cvves[iSpecies];
  }

  /*--- Calculate mixture tr & ve conductivities ---*/
  thermalCondTr = 0.0;
  thermalCondVe = 0.0;
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    thermalCondTr += molarFracWBE[iSpecies] * ks[iSpecies] / phis[iSpecies];
    thermalCondVe += molarFracWBE[iSpecies] * kves[iSpecies] / phis[iSpecies];
  }

  thermalConductivities[0] = thermalCondTr;
  thermalConductivities[1] = thermalCondVe;
}

su2double CSU2TCLib::ComputeCollisionCrossSection(unsigned iSpecies, unsigned jSpecies, su2double valT, bool d1,
                                                  bool coulomb) {
  const su2double pi = PI_NUMBER;
  const su2double na = AVOGAD_CONSTANT;

  if (coulomb) {
    const su2double eCgs = FUND_ELEC_CHARGE_CGS;                 // CGS unit of fundamental electric charge
    const su2double kbCgs = BOLTZMANN_CONSTANT * 1E7;            // CGS unit of Boltzmann Constant
    const su2double neCgs = na * rhos[0] / molarMass[0] * 1E-6;  // CGS unit of electron number density

    const su2double debyeLength = sqrt(kbCgs * valT / 4 / pi / neCgs / pow(eCgs, 2));
    const su2double tStar = debyeLength / (pow(eCgs, 2) / (kbCgs * valT));

    /*--- Compute the collisionion cross section ---*/
    // Note: Omega11 is used for diffusion, viscosity, translational, internal, and reaction components of
    //       thermal conductivity
    //       Omega22 is used for viscosity and translational components of thermal conductivity

    if (omega11(iSpecies, jSpecies, 0) == 1.0 && d1) {
      return 1E-20 * 5E15 * pi * pow((debyeLength / valT), 2) * log(d1A * tStar * (1 - C1_a * exp(-c1_a * tStar)) + 1);
    }
    if (omega11(iSpecies, jSpecies, 0) == -1.0 && d1) {
      return 1E-20 * 5E15 * pi * pow((debyeLength / valT), 2) * log(d1R * tStar * (1 - C1_r * exp(-c1_r * tStar)) + 1);
    } else if (omega22(iSpecies, jSpecies, 0) == 1.0 && !d1) {
      return 1E-20 * 5E15 * pi * pow((debyeLength / valT), 2) * log(d2A * tStar * (1 - C2_a * exp(-c2_a * tStar)) + 1);
    } else {
      return 1E-20 * 5E15 * pi * pow((debyeLength / valT), 2) * log(d2R * tStar * (1 - C2_r * exp(-c2_r * tStar)) + 1);
    }

  } else {
    if (d1) {
      return 1E-20 * omega11(iSpecies, jSpecies, 3) *
             pow(valT, omega11(iSpecies, jSpecies, 0) * log(valT) * log(valT) +
                           omega11(iSpecies, jSpecies, 1) * log(valT) + omega11(iSpecies, jSpecies, 2));
    }
    return 1E-20 * omega22(iSpecies, jSpecies, 3) *
           pow(valT, omega22(iSpecies, jSpecies, 0) * log(valT) * log(valT) +
                         omega22(iSpecies, jSpecies, 1) * log(valT) + omega22(iSpecies, jSpecies, 2));
  }
}

su2double CSU2TCLib::ComputeCollisionDelta(unsigned iSpecies, unsigned jSpecies, su2double mi, su2double mj,
                                           su2double valT, bool d1) {
  bool coulomb = false;
  if (abs(omega11(iSpecies, jSpecies, 0)) == 1.0 && ionization) {
    coulomb = true;
  }

  const su2double omegaIj = ComputeCollisionCrossSection(iSpecies, jSpecies, valT, d1, coulomb);
  const su2double pi = PI_NUMBER;
  su2double delta = 0.0;

  if (d1) {
    delta = 8.0 / 3.0 * sqrt((2.0 * mi * mj) / (pi * ru * valT * (mi + mj))) * omegaIj;  // d1_ij
  } else {
    delta = 16.0 / 5.0 * sqrt((2.0 * mi * mj) / (pi * ru * valT * (mi + mj))) * omegaIj;  // d2_ij
  }
  return fmin(delta, 1E16);
}

void CSU2TCLib::DiffusionCoeffGY() {
  /*--- Calculate mixture gas constant ---*/
  su2double gamT = 0.0;
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    gamT += rhos[iSpecies] / (density * molarMass[iSpecies]);
  }

  /*--- Mixture thermal conductivity via Gupta-Yos approximation ---*/
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    /*--- Initialize the species diffusion coefficient ---*/
    diffusionCoeff[iSpecies] = 0.0;

    /*--- Calculate molar concentration ---*/
    const su2double mi = (molarMass[iSpecies] + EPS);
    const su2double gamI = rhos[iSpecies] / (density * mi);
    su2double denom = 0.0;

    for (jSpecies = 0; jSpecies < nSpecies; jSpecies++) {
      if (jSpecies != iSpecies) {
        const su2double mj = (molarMass[jSpecies] + EPS);
        const su2double gamJ = rhos[jSpecies] / (density * mj);

        const su2double kb = BOLTZMANN_CONSTANT;

        const su2double tCol = (iSpecies == 0 && ionization) ? tve : t;

        su2double d1Ij = ComputeCollisionDelta(iSpecies, jSpecies, mi, mj, tCol, true);

        const su2double dIj = kb * tCol / (pressure * d1Ij);
        denom += gamJ / dIj;
      }
    }
    /*--- Calculate species diffusion coefficient ---*/
    diffusionCoeff[iSpecies] = (gamT * gamT * mi * (1 - mi * gamI) / denom);
  }
}

void CSU2TCLib::ViscosityGY() {
  const su2double na = AVOGAD_CONSTANT;
  mu = 0.0;

  /*--- Mixture viscosity via Gupta-Yos approximation ---*/
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    su2double denom = 0.0;

    /*--- Calculate molar concentration ---*/
    const su2double mi = (molarMass[iSpecies] + EPS);
    const su2double gamI = rhos[iSpecies] / (density * mi);

    for (jSpecies = 0; jSpecies < nSpecies; jSpecies++) {
      const su2double mj = (molarMass[jSpecies] + EPS);
      const su2double gamJ = rhos[jSpecies] / (density * mj);

      const su2double tCol = (iSpecies == 0 && ionization) ? tve : t;

      su2double d2Ij = ComputeCollisionDelta(iSpecies, jSpecies, mi, mj, tCol, false);

      denom += gamJ * d2Ij;
    }
    /*--- Calculate species laminar viscosity ---*/
    mu += (mi / na * gamI) / denom;
  }
}

void CSU2TCLib::ThermalConductivitiesGY() {
  const su2double na = AVOGAD_CONSTANT;
  const su2double kb = BOLTZMANN_CONSTANT;

  /*--- Mixture vibrational-electronic specific heat ---*/
  const auto valCvves = ComputeSpeciesCvVibEle(tve);
  su2double rhoCvve = 0.0;
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) rhoCvve += rhos[iSpecies] * valCvves[iSpecies];
  const su2double valCvve = rhoCvve / density;

  /*--- Calculate mixture gas constant ---*/
  su2double r = 0.0;
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    r += ru / molarMass[iSpecies] * rhos[iSpecies] / density;
  }

  /*--- Mixture thermal conductivity via Gupta-Yos approximation ---*/
  su2double valThermalCondTr = 0.0;
  su2double valThermalCondVe = 0.0;
  for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
    /*--- Calculate molar concentration ---*/
    const su2double capMi = (molarMass[iSpecies] + EPS);
    const su2double mi = capMi / na;
    const su2double gamI = rhos[iSpecies] / (density * capMi);
    su2double denomT = 0.0;
    su2double denomR = 0.0;
    su2double denomRe = 0.0;

    for (jSpecies = 0; jSpecies < nSpecies; jSpecies++) {
      const su2double capMj = (molarMass[jSpecies] + EPS);
      const su2double mj = capMj / na;
      const su2double gamJ = rhos[iSpecies] / (density * capMj);
      const su2double aIj = 1.0 + (1.0 - mi / mj) * (0.45 - 2.54 * mi / mj) / ((1.0 + mi / mj) * (1.0 + mi / mj));

      const su2double tCol = ((iSpecies == 0 && ionization) || (jSpecies == 0 && ionization)) ? tve : t;

      su2double d1Ij = ComputeCollisionDelta(iSpecies, jSpecies, capMi, capMj, tCol, true);
      su2double d2Ij = ComputeCollisionDelta(iSpecies, jSpecies, capMi, capMj, tCol, false);

      if (jSpecies == 0 && ionization) {
        denomT += 3.54 * gamJ * d2Ij;
      } else {
        denomT += aIj * gamJ * d2Ij;
      }

      denomR += gamJ * d1Ij;
      denomRe += gamJ * d2Ij;
    }

    /*--- Prevent divide by 0 ---*/
    if (denomT <= 0.0) denomT = EPS;
    if (denomR <= 0.0) denomR = EPS;
    if (denomRe <= 0.0) denomRe = EPS;

    /*--- Translational contribution to thermal conductivity ---*/
    if (!ionization || iSpecies != 0) valThermalCondTr += ((15.0 / 4.0) * kb * gamI / denomT);

    /*--- Rotational contribution to thermal conductivity ---*/
    if (rotationModes[iSpecies] != 0.0) valThermalCondTr += (kb * gamI / denomR);

    /*--- Vibrational-electronic contribution to thermal conductivity ---*/
    if ((!ionization || iSpecies != 0) && rotationModes[iSpecies] != 0.0)
      valThermalCondVe += (kb * valCvve / r * gamI / denomR);

    if (ionization && iSpecies == 0) valThermalCondVe += ((15.0 / 4.0) * kb * gamI / (1.45 * denomRe));
  }

  thermalConductivities[0] = valThermalCondTr;
  thermalConductivities[1] = valThermalCondVe;
}

void CSU2TCLib::ViscositySuth() {
  su2double tNd = t / tRefSuth;

  /*--- Calculate mixture laminar viscosity ---*/
  mu = muRef[0] * tNd * sqrt(tNd) * ((tRefSuth + smRef[0]) / (t + smRef[0]));
}

void CSU2TCLib::ThermalConductivitiesSuth() {
  /*--- Compute mixture quantities ---*/
  su2double mass = 0.0, rho = 0.0;
  for (unsigned short ii = 0; ii < nSpecies; ii++) rho += rhos[ii];
  for (unsigned short ii = 0; ii < nSpecies; ii++) mass += rhos[ii] / rho * molarMass[ii];

  su2double cvtr = ComputerhoCvtr() / rho;
  su2double valCvve = ComputerhoCvve() / rho;

  /*--- Compute simple Kve scaling factor ---*/
  su2double scl = valCvve / cvtr;

  /*--- Compute k's using Sutherland's law ---*/
  su2double tNd = t / tRefSuth;
  su2double k = kRef[0] * tNd * sqrt(tNd) * ((tRefSuth + skRef[0]) / (t + skRef[0]));
  su2double kve = scl * k;

  thermalConductivities[0] = k;
  thermalConductivities[1] = kve;
}

vector<su2double>& CSU2TCLib::ComputeTemperatures(vector<su2double>& valRhos, su2double rhoE, su2double rhoEve,
                                                  su2double rhoEvel, su2double tveOld) {
  rhos = valRhos;

  /*----------Translational temperature----------*/
  su2double rhoEF = 0.0;
  su2double rhoERef = 0.0;
  su2double rhoCvtr = 0.0;
  for (iSpecies = nEl; iSpecies < nSpecies; iSpecies++) {
    rhoCvtr += rhos[iSpecies] * cvtrs[iSpecies];
    rhoERef += rhos[iSpecies] * cvtrs[iSpecies] * refTemperature[iSpecies];
    rhoEF += rhos[iSpecies] * (enthalpyFormation[iSpecies] - ru / molarMass[iSpecies] * refTemperature[iSpecies]);
  }

  t = (rhoE - rhoEve - rhoEF + rhoERef - rhoEvel) / rhoCvtr;

  /*--- Set temperature clipping values ---*/
  const su2double tmin = 50.0;
  const su2double tmax = 8E4;
  const su2double tvemin = 50.0;
  const su2double tvemax = 8E4;
  su2double tveO = 50.0;
  su2double tve2 = 8E4;

  /* Determine if the temperature lies within the acceptable range */
  if (tveOld < 1) tveOld = t;  // For first fluid iteration
  if (t < tmin)
    t = tmin;
  else if (t > tmax)
    t = tmax;
  if (tveOld < tvemin)
    tveOld = tvemin;
  else if (tveOld > tvemax)
    tveOld = tvemax;

  /*--- Set vibrational temperature algorithm parameters ---*/
  const su2double nRtol = 1.0E-6;       // Tolerance for the Newton-Raphson method
  const su2double btol = 1.0E-6;        // Tolerance for the Bisection method
  const unsigned short maxBIter = 100;  // Maximum Bisection method iterations
  const unsigned short maxNIter = 100;  // Maximum Newton-Raphson iterations
  const su2double scale = 0.9;          // Scaling factor for Newton-Raphson step

  /*--- Execute a Newton-Raphson root-finding method for Tve ---*/
  // Initialize solution
  tve = tveOld;

  bool bconvg = false;
  bool nRconvg = false;
  su2double rhoEveT = 0.0, rhoCvve = 0.0;

  /*--- Newton-Raphson Method --*/
  for (unsigned short iIter = 0; iIter < maxNIter; iIter++) {
    rhoEveT = rhoCvve = 0.0;
    const auto& valEves = ComputeSpeciesEve(tve);
    const auto& valCvves = ComputeSpeciesCvVibEle(tve);

    for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
      rhoEveT += rhos[iSpecies] * valEves[iSpecies];
      rhoCvve += rhos[iSpecies] * valCvves[iSpecies];
    }

    /*--- Find the roots ---*/
    su2double f = rhoEve - rhoEveT;
    su2double df = -rhoCvve;
    tve2 = tve - (f / df) * scale;

    /*--- Check for convergence ---*/
    if ((fabs(tve2 - tve) < nRtol) && (tve > tvemin) && (tve < tvemax)) {
      nRconvg = true;
      tve = tve2;
      break;
    }
    tve = tve2;
  }

  // If the Newton-Raphson method has converged, assign the value of Tve.
  // Otherwise, execute a bisection root-finding method
  tveO = tvemin;
  tve2 = tvemax;
  if (!nRconvg) {
    for (unsigned short iIter = 0; iIter < maxBIter; iIter++) {
      tve = (tveO + tve2) / 2.0;
      const auto& valEves = ComputeSpeciesEve(tve);
      rhoEveT = 0.0;
      for (iSpecies = 0; iSpecies < nSpecies; iSpecies++) rhoEveT += rhos[iSpecies] * valEves[iSpecies];
      if (fabs(rhoEveT - rhoEve) < btol) {
        bconvg = true;
        break;
      }
      if (rhoEveT > rhoEve)
        tve2 = tve;
      else
        tveO = tve;
    }
  }

  // If absolutely no convergence, then assign to the TR temperature
  if (!nRconvg && !bconvg) {
    tve = t;
  }

  temperatures[0] = t;
  temperatures[1] = tve;

  return temperatures;
}

void CSU2TCLib::GetChemistryEquilConstants(unsigned short iReaction) {
  if (gasModel == "O2") {
    // THESE ARE UNUSED.  SHOULD WE KEEP????  Good for future?
    // O2 + M -> 2O + M
    rxnConstantTable(0, 0) = 1.8103;
    rxnConstantTable(0, 1) = 1.9607;
    rxnConstantTable(0, 2) = 3.5716;
    rxnConstantTable(0, 3) = -7.3623;
    rxnConstantTable(0, 4) = 0.083861;
    rxnConstantTable(1, 0) = 0.91354;
    rxnConstantTable(1, 1) = 2.3160;
    rxnConstantTable(1, 2) = 2.2885;
    rxnConstantTable(1, 3) = -6.7969;
    rxnConstantTable(1, 4) = 0.046338;
    rxnConstantTable(2, 0) = 0.64183;
    rxnConstantTable(2, 1) = 2.4253;
    rxnConstantTable(2, 2) = 1.9026;
    rxnConstantTable(2, 3) = -6.6277;
    rxnConstantTable(2, 4) = 0.035151;
    rxnConstantTable(3, 0) = 0.55388;
    rxnConstantTable(3, 1) = 2.4600;
    rxnConstantTable(3, 2) = 1.7763;
    rxnConstantTable(3, 3) = -6.5720;
    rxnConstantTable(3, 4) = 0.031445;
    rxnConstantTable(4, 0) = 0.52455;
    rxnConstantTable(4, 1) = 2.4715;
    rxnConstantTable(4, 2) = 1.7342;
    rxnConstantTable(4, 3) = -6.55534;
    rxnConstantTable(4, 4) = 0.030209;
    rxnConstantTable(5, 0) = 0.50989;
    rxnConstantTable(5, 1) = 2.4773;
    rxnConstantTable(5, 2) = 1.7132;
    rxnConstantTable(5, 3) = -6.5441;
    rxnConstantTable(5, 4) = 0.029591;

  } else if (gasModel == "N2") {
    // N2 + M -> 2N + M
    rxnConstantTable(0, 0) = 3.4907;
    rxnConstantTable(0, 1) = 0.83133;
    rxnConstantTable(0, 2) = 4.0978;
    rxnConstantTable(0, 3) = -12.728;
    rxnConstantTable(0, 4) = 0.07487;  // n = 1E14
    rxnConstantTable(1, 0) = 2.0723;
    rxnConstantTable(1, 1) = 1.38970;
    rxnConstantTable(1, 2) = 2.0617;
    rxnConstantTable(1, 3) = -11.828;
    rxnConstantTable(1, 4) = 0.015105;  // n = 1E15
    rxnConstantTable(2, 0) = 1.6060;
    rxnConstantTable(2, 1) = 1.57320;
    rxnConstantTable(2, 2) = 1.3923;
    rxnConstantTable(2, 3) = -11.533;
    rxnConstantTable(2, 4) = -0.004543;  // n = 1E16
    rxnConstantTable(3, 0) = 1.5351;
    rxnConstantTable(3, 1) = 1.60610;
    rxnConstantTable(3, 2) = 1.2993;
    rxnConstantTable(3, 3) = -11.494;
    rxnConstantTable(3, 4) = -0.00698;  // n = 1E17
    rxnConstantTable(4, 0) = 1.4766;
    rxnConstantTable(4, 1) = 1.62910;
    rxnConstantTable(4, 2) = 1.2153;
    rxnConstantTable(4, 3) = -11.457;
    rxnConstantTable(4, 4) = -0.00944;  // n = 1E18
    rxnConstantTable(5, 0) = 1.4766;
    rxnConstantTable(5, 1) = 1.62910;
    rxnConstantTable(5, 2) = 1.2153;
    rxnConstantTable(5, 3) = -11.457;
    rxnConstantTable(5, 4) = -0.00944;  // n = 1E19

  } else if (gasModel == "AIR-5") {
    if (iReaction <= 4) {
      // N2 + M -> 2N + M
      rxnConstantTable(0, 0) = 3.4907;
      rxnConstantTable(0, 1) = 0.83133;
      rxnConstantTable(0, 2) = 4.0978;
      rxnConstantTable(0, 3) = -12.728;
      rxnConstantTable(0, 4) = 0.07487;  // n = 1E14
      rxnConstantTable(1, 0) = 2.0723;
      rxnConstantTable(1, 1) = 1.38970;
      rxnConstantTable(1, 2) = 2.0617;
      rxnConstantTable(1, 3) = -11.828;
      rxnConstantTable(1, 4) = 0.015105;  // n = 1E15
      rxnConstantTable(2, 0) = 1.6060;
      rxnConstantTable(2, 1) = 1.57320;
      rxnConstantTable(2, 2) = 1.3923;
      rxnConstantTable(2, 3) = -11.533;
      rxnConstantTable(2, 4) = -0.004543;  // n = 1E16
      rxnConstantTable(3, 0) = 1.5351;
      rxnConstantTable(3, 1) = 1.60610;
      rxnConstantTable(3, 2) = 1.2993;
      rxnConstantTable(3, 3) = -11.494;
      rxnConstantTable(3, 4) = -0.00698;  // n = 1E17
      rxnConstantTable(4, 0) = 1.4766;
      rxnConstantTable(4, 1) = 1.62910;
      rxnConstantTable(4, 2) = 1.2153;
      rxnConstantTable(4, 3) = -11.457;
      rxnConstantTable(4, 4) = -0.00944;  // n = 1E18
      rxnConstantTable(5, 0) = 1.4766;
      rxnConstantTable(5, 1) = 1.62910;
      rxnConstantTable(5, 2) = 1.2153;
      rxnConstantTable(5, 3) = -11.457;
      rxnConstantTable(5, 4) = -0.00944;  // n = 1E19

    } else if (iReaction > 4 && iReaction <= 9) {
      // O2 + M -> 2O + M
      rxnConstantTable(0, 0) = 1.8103;
      rxnConstantTable(0, 1) = 1.9607;
      rxnConstantTable(0, 2) = 3.5716;
      rxnConstantTable(0, 3) = -7.3623;
      rxnConstantTable(0, 4) = 0.083861;
      rxnConstantTable(1, 0) = 0.91354;
      rxnConstantTable(1, 1) = 2.3160;
      rxnConstantTable(1, 2) = 2.2885;
      rxnConstantTable(1, 3) = -6.7969;
      rxnConstantTable(1, 4) = 0.046338;
      rxnConstantTable(2, 0) = 0.64183;
      rxnConstantTable(2, 1) = 2.4253;
      rxnConstantTable(2, 2) = 1.9026;
      rxnConstantTable(2, 3) = -6.6277;
      rxnConstantTable(2, 4) = 0.035151;
      rxnConstantTable(3, 0) = 0.55388;
      rxnConstantTable(3, 1) = 2.4600;
      rxnConstantTable(3, 2) = 1.7763;
      rxnConstantTable(3, 3) = -6.5720;
      rxnConstantTable(3, 4) = 0.031445;
      rxnConstantTable(4, 0) = 0.52455;
      rxnConstantTable(4, 1) = 2.4715;
      rxnConstantTable(4, 2) = 1.7342;
      rxnConstantTable(4, 3) = -6.55534;
      rxnConstantTable(4, 4) = 0.030209;
      rxnConstantTable(5, 0) = 0.50989;
      rxnConstantTable(5, 1) = 2.4773;
      rxnConstantTable(5, 2) = 1.7132;
      rxnConstantTable(5, 3) = -6.5441;
      rxnConstantTable(5, 4) = 0.029591;

    } else if (iReaction > 9 && iReaction <= 14) {
      // NO + M -> N + O + M
      rxnConstantTable(0, 0) = 2.1649;
      rxnConstantTable(0, 1) = 0.078577;
      rxnConstantTable(0, 2) = 2.8508;
      rxnConstantTable(0, 3) = -8.5422;
      rxnConstantTable(0, 4) = 0.053043;
      rxnConstantTable(1, 0) = 1.0072;
      rxnConstantTable(1, 1) = 0.53545;
      rxnConstantTable(1, 2) = 1.1911;
      rxnConstantTable(1, 3) = -7.8098;
      rxnConstantTable(1, 4) = 0.004394;
      rxnConstantTable(2, 0) = 0.63817;
      rxnConstantTable(2, 1) = 0.68189;
      rxnConstantTable(2, 2) = 0.66336;
      rxnConstantTable(2, 3) = -7.5773;
      rxnConstantTable(2, 4) = -0.011025;
      rxnConstantTable(3, 0) = 0.55889;
      rxnConstantTable(3, 1) = 0.71558;
      rxnConstantTable(3, 2) = 0.55396;
      rxnConstantTable(3, 3) = -7.5304;
      rxnConstantTable(3, 4) = -0.014089;
      rxnConstantTable(4, 0) = 0.5150;
      rxnConstantTable(4, 1) = 0.73286;
      rxnConstantTable(4, 2) = 0.49096;
      rxnConstantTable(4, 3) = -7.5025;
      rxnConstantTable(4, 4) = -0.015938;
      rxnConstantTable(5, 0) = 0.50765;
      rxnConstantTable(5, 1) = 0.73575;
      rxnConstantTable(5, 2) = 0.48042;
      rxnConstantTable(5, 3) = -7.4979;
      rxnConstantTable(5, 4) = -0.016247;

    } else if (iReaction == 15) {
      // N2 + O -> NO + N
      rxnConstantTable(0, 0) = 1.3261;
      rxnConstantTable(0, 1) = 0.75268;
      rxnConstantTable(0, 2) = 1.2474;
      rxnConstantTable(0, 3) = -4.1857;
      rxnConstantTable(0, 4) = 0.02184;
      rxnConstantTable(1, 0) = 1.0653;
      rxnConstantTable(1, 1) = 0.85417;
      rxnConstantTable(1, 2) = 0.87093;
      rxnConstantTable(1, 3) = -4.0188;
      rxnConstantTable(1, 4) = 0.010721;
      rxnConstantTable(2, 0) = 0.96794;
      rxnConstantTable(2, 1) = 0.89131;
      rxnConstantTable(2, 2) = 0.7291;
      rxnConstantTable(2, 3) = -3.9555;
      rxnConstantTable(2, 4) = 0.006488;
      rxnConstantTable(3, 0) = 0.97646;
      rxnConstantTable(3, 1) = 0.89043;
      rxnConstantTable(3, 2) = 0.74572;
      rxnConstantTable(3, 3) = -3.9642;
      rxnConstantTable(3, 4) = 0.007123;
      rxnConstantTable(4, 0) = 0.96188;
      rxnConstantTable(4, 1) = 0.89617;
      rxnConstantTable(4, 2) = 0.72479;
      rxnConstantTable(4, 3) = -3.955;
      rxnConstantTable(4, 4) = 0.006509;
      rxnConstantTable(5, 0) = 0.96921;
      rxnConstantTable(5, 1) = 0.89329;
      rxnConstantTable(5, 2) = 0.73531;
      rxnConstantTable(5, 3) = -3.9596;
      rxnConstantTable(5, 4) = 0.006818;

    } else if (iReaction == 16) {
      // NO + O -> O2 + N
      rxnConstantTable(0, 0) = 0.35438;
      rxnConstantTable(0, 1) = -1.8821;
      rxnConstantTable(0, 2) = -0.72111;
      rxnConstantTable(0, 3) = -1.1797;
      rxnConstantTable(0, 4) = -0.030831;
      rxnConstantTable(1, 0) = 0.093613;
      rxnConstantTable(1, 1) = -1.7806;
      rxnConstantTable(1, 2) = -1.0975;
      rxnConstantTable(1, 3) = -1.0128;
      rxnConstantTable(1, 4) = -0.041949;
      rxnConstantTable(2, 0) = -0.003732;
      rxnConstantTable(2, 1) = -1.7434;
      rxnConstantTable(2, 2) = -1.2394;
      rxnConstantTable(2, 3) = -0.94952;
      rxnConstantTable(2, 4) = -0.046182;
      rxnConstantTable(3, 0) = 0.004815;
      rxnConstantTable(3, 1) = -1.7443;
      rxnConstantTable(3, 2) = -1.2227;
      rxnConstantTable(3, 3) = -0.95824;
      rxnConstantTable(3, 4) = -0.045545;
      rxnConstantTable(4, 0) = -0.009758;
      rxnConstantTable(4, 1) = -1.7386;
      rxnConstantTable(4, 2) = -1.2436;
      rxnConstantTable(4, 3) = -0.949;
      rxnConstantTable(4, 4) = -0.046159;
      rxnConstantTable(5, 0) = -0.002428;
      rxnConstantTable(5, 1) = -1.7415;
      rxnConstantTable(5, 2) = -1.2331;
      rxnConstantTable(5, 3) = -0.95365;
      rxnConstantTable(5, 4) = -0.04585;
    }

  } else if (gasModel == "AIR-7") {
    if (iReaction <= 5) {
      // N2 + M -> 2N + M
      rxnConstantTable(0, 0) = 3.4907;
      rxnConstantTable(0, 1) = 0.83133;
      rxnConstantTable(0, 2) = 4.0978;
      rxnConstantTable(0, 3) = -12.728;
      rxnConstantTable(0, 4) = 0.07487;  // n = 1E14
      rxnConstantTable(1, 0) = 2.0723;
      rxnConstantTable(1, 1) = 1.38970;
      rxnConstantTable(1, 2) = 2.0617;
      rxnConstantTable(1, 3) = -11.828;
      rxnConstantTable(1, 4) = 0.015105;  // n = 1E15
      rxnConstantTable(2, 0) = 1.6060;
      rxnConstantTable(2, 1) = 1.57320;
      rxnConstantTable(2, 2) = 1.3923;
      rxnConstantTable(2, 3) = -11.533;
      rxnConstantTable(2, 4) = -0.004543;  // n = 1E16
      rxnConstantTable(3, 0) = 1.5351;
      rxnConstantTable(3, 1) = 1.60610;
      rxnConstantTable(3, 2) = 1.2993;
      rxnConstantTable(3, 3) = -11.494;
      rxnConstantTable(3, 4) = -0.00698;  // n = 1E17
      rxnConstantTable(4, 0) = 1.4766;
      rxnConstantTable(4, 1) = 1.62910;
      rxnConstantTable(4, 2) = 1.2153;
      rxnConstantTable(4, 3) = -11.457;
      rxnConstantTable(4, 4) = -0.00944;  // n = 1E18
      rxnConstantTable(5, 0) = 1.4766;
      rxnConstantTable(5, 1) = 1.62910;
      rxnConstantTable(5, 2) = 1.2153;
      rxnConstantTable(5, 3) = -11.457;
      rxnConstantTable(5, 4) = -0.00944;  // n = 1E19

    } else if (iReaction > 5 && iReaction <= 11) {
      // O2 + M -> 2O + M
      rxnConstantTable(0, 0) = 1.8103;
      rxnConstantTable(0, 1) = 1.9607;
      rxnConstantTable(0, 2) = 3.5716;
      rxnConstantTable(0, 3) = -7.3623;
      rxnConstantTable(0, 4) = 0.083861;
      rxnConstantTable(1, 0) = 0.91354;
      rxnConstantTable(1, 1) = 2.3160;
      rxnConstantTable(1, 2) = 2.2885;
      rxnConstantTable(1, 3) = -6.7969;
      rxnConstantTable(1, 4) = 0.046338;
      rxnConstantTable(2, 0) = 0.64183;
      rxnConstantTable(2, 1) = 2.4253;
      rxnConstantTable(2, 2) = 1.9026;
      rxnConstantTable(2, 3) = -6.6277;
      rxnConstantTable(2, 4) = 0.035151;
      rxnConstantTable(3, 0) = 0.55388;
      rxnConstantTable(3, 1) = 2.4600;
      rxnConstantTable(3, 2) = 1.7763;
      rxnConstantTable(3, 3) = -6.5720;
      rxnConstantTable(3, 4) = 0.031445;
      rxnConstantTable(4, 0) = 0.52455;
      rxnConstantTable(4, 1) = 2.4715;
      rxnConstantTable(4, 2) = 1.7342;
      rxnConstantTable(4, 3) = -6.55534;
      rxnConstantTable(4, 4) = 0.030209;
      rxnConstantTable(5, 0) = 0.50989;
      rxnConstantTable(5, 1) = 2.4773;
      rxnConstantTable(5, 2) = 1.7132;
      rxnConstantTable(5, 3) = -6.5441;
      rxnConstantTable(5, 4) = 0.029591;

    } else if (iReaction > 11 && iReaction <= 17) {
      // NO + M -> N + O + M
      rxnConstantTable(0, 0) = 2.1649;
      rxnConstantTable(0, 1) = 0.078577;
      rxnConstantTable(0, 2) = 2.8508;
      rxnConstantTable(0, 3) = -8.5422;
      rxnConstantTable(0, 4) = 0.053043;
      rxnConstantTable(1, 0) = 1.0072;
      rxnConstantTable(1, 1) = 0.53545;
      rxnConstantTable(1, 2) = 1.1911;
      rxnConstantTable(1, 3) = -7.8098;
      rxnConstantTable(1, 4) = 0.004394;
      rxnConstantTable(2, 0) = 0.63817;
      rxnConstantTable(2, 1) = 0.68189;
      rxnConstantTable(2, 2) = 0.66336;
      rxnConstantTable(2, 3) = -7.5773;
      rxnConstantTable(2, 4) = -0.011025;
      rxnConstantTable(3, 0) = 0.55889;
      rxnConstantTable(3, 1) = 0.71558;
      rxnConstantTable(3, 2) = 0.55396;
      rxnConstantTable(3, 3) = -7.5304;
      rxnConstantTable(3, 4) = -0.014089;
      rxnConstantTable(4, 0) = 0.5150;
      rxnConstantTable(4, 1) = 0.73286;
      rxnConstantTable(4, 2) = 0.49096;
      rxnConstantTable(4, 3) = -7.5025;
      rxnConstantTable(4, 4) = -0.015938;
      rxnConstantTable(5, 0) = 0.50765;
      rxnConstantTable(5, 1) = 0.73575;
      rxnConstantTable(5, 2) = 0.48042;
      rxnConstantTable(5, 3) = -7.4979;
      rxnConstantTable(5, 4) = -0.016247;

    } else if (iReaction == 18) {
      // N2 + O -> NO + N
      rxnConstantTable(0, 0) = 1.3261;
      rxnConstantTable(0, 1) = 0.75268;
      rxnConstantTable(0, 2) = 1.2474;
      rxnConstantTable(0, 3) = -4.1857;
      rxnConstantTable(0, 4) = 0.02184;
      rxnConstantTable(1, 0) = 1.0653;
      rxnConstantTable(1, 1) = 0.85417;
      rxnConstantTable(1, 2) = 0.87093;
      rxnConstantTable(1, 3) = -4.0188;
      rxnConstantTable(1, 4) = 0.010721;
      rxnConstantTable(2, 0) = 0.96794;
      rxnConstantTable(2, 1) = 0.89131;
      rxnConstantTable(2, 2) = 0.7291;
      rxnConstantTable(2, 3) = -3.9555;
      rxnConstantTable(2, 4) = 0.006488;
      rxnConstantTable(3, 0) = 0.97646;
      rxnConstantTable(3, 1) = 0.89043;
      rxnConstantTable(3, 2) = 0.74572;
      rxnConstantTable(3, 3) = -3.9642;
      rxnConstantTable(3, 4) = 0.007123;
      rxnConstantTable(4, 0) = 0.96188;
      rxnConstantTable(4, 1) = 0.89617;
      rxnConstantTable(4, 2) = 0.72479;
      rxnConstantTable(4, 3) = -3.955;
      rxnConstantTable(4, 4) = 0.006509;
      rxnConstantTable(5, 0) = 0.96921;
      rxnConstantTable(5, 1) = 0.89329;
      rxnConstantTable(5, 2) = 0.73531;
      rxnConstantTable(5, 3) = -3.9596;
      rxnConstantTable(5, 4) = 0.006818;

    } else if (iReaction == 19) {
      // NO + O -> O2 + N
      rxnConstantTable(0, 0) = 0.35438;
      rxnConstantTable(0, 1) = -1.8821;
      rxnConstantTable(0, 2) = -0.72111;
      rxnConstantTable(0, 3) = -1.1797;
      rxnConstantTable(0, 4) = -0.030831;
      rxnConstantTable(1, 0) = 0.093613;
      rxnConstantTable(1, 1) = -1.7806;
      rxnConstantTable(1, 2) = -1.0975;
      rxnConstantTable(1, 3) = -1.0128;
      rxnConstantTable(1, 4) = -0.041949;
      rxnConstantTable(2, 0) = -0.003732;
      rxnConstantTable(2, 1) = -1.7434;
      rxnConstantTable(2, 2) = -1.2394;
      rxnConstantTable(2, 3) = -0.94952;
      rxnConstantTable(2, 4) = -0.046182;
      rxnConstantTable(3, 0) = 0.004815;
      rxnConstantTable(3, 1) = -1.7443;
      rxnConstantTable(3, 2) = -1.2227;
      rxnConstantTable(3, 3) = -0.95824;
      rxnConstantTable(3, 4) = -0.045545;
      rxnConstantTable(4, 0) = -0.009758;
      rxnConstantTable(4, 1) = -1.7386;
      rxnConstantTable(4, 2) = -1.2436;
      rxnConstantTable(4, 3) = -0.949;
      rxnConstantTable(4, 4) = -0.046159;
      rxnConstantTable(5, 0) = -0.002428;
      rxnConstantTable(5, 1) = -1.7415;
      rxnConstantTable(5, 2) = -1.2331;
      rxnConstantTable(5, 3) = -0.95365;
      rxnConstantTable(5, 4) = -0.04585;

    } else if (iReaction == 20) {
      // N + O -> NO+ + e-
      rxnConstantTable(0, 0) = -2.1852;
      rxnConstantTable(0, 1) = -6.6709;
      rxnConstantTable(0, 2) = -4.2968;
      rxnConstantTable(0, 3) = -2.2175;
      rxnConstantTable(0, 4) = -0.050748;
      rxnConstantTable(1, 0) = -1.0276;
      rxnConstantTable(1, 1) = -7.1278;
      rxnConstantTable(1, 2) = -2.637;
      rxnConstantTable(1, 3) = -2.95;
      rxnConstantTable(1, 4) = -0.0021;
      rxnConstantTable(2, 0) = -0.65871;
      rxnConstantTable(2, 1) = -7.2742;
      rxnConstantTable(2, 2) = -2.1096;
      rxnConstantTable(2, 3) = -3.1823;
      rxnConstantTable(2, 4) = 0.01331;
      rxnConstantTable(3, 0) = -0.57924;
      rxnConstantTable(3, 1) = -7.3079;
      rxnConstantTable(3, 2) = -1.9999;
      rxnConstantTable(3, 3) = -3.2294;
      rxnConstantTable(3, 4) = 0.016382;
      rxnConstantTable(4, 0) = -0.53538;
      rxnConstantTable(4, 1) = -7.3252;
      rxnConstantTable(4, 2) = -1.937;
      rxnConstantTable(4, 3) = -3.2572;
      rxnConstantTable(4, 4) = 0.01823;
      rxnConstantTable(5, 0) = -0.52801;
      rxnConstantTable(5, 1) = -7.3281;
      rxnConstantTable(5, 2) = -1.9264;
      rxnConstantTable(5, 3) = -3.2618;
      rxnConstantTable(5, 4) = 0.01854;

    } else if (iReaction == 21) {
      // N2 + e -> N + N + e
      rxnConstantTable(0, 0) = 3.4907;
      rxnConstantTable(0, 1) = 0.83133;
      rxnConstantTable(0, 2) = 4.0978;
      rxnConstantTable(0, 3) = -12.728;
      rxnConstantTable(0, 4) = 0.07487;
      rxnConstantTable(1, 0) = 2.0723;
      rxnConstantTable(1, 1) = 1.3897;
      rxnConstantTable(1, 2) = 2.0617;
      rxnConstantTable(1, 3) = -11.828;
      rxnConstantTable(1, 4) = 0.015105;
      rxnConstantTable(2, 0) = 1.6060;
      rxnConstantTable(2, 1) = 1.5732;
      rxnConstantTable(2, 2) = 1.3923;
      rxnConstantTable(2, 3) = -11.533;
      rxnConstantTable(2, 4) = -0.004543;
      rxnConstantTable(3, 0) = 1.5351;
      rxnConstantTable(3, 1) = 1.6061;
      rxnConstantTable(3, 2) = 1.2993;
      rxnConstantTable(3, 3) = -11.494;
      rxnConstantTable(3, 4) = -0.00698;
      rxnConstantTable(4, 0) = 1.4766;
      rxnConstantTable(4, 1) = 1.6291;
      rxnConstantTable(4, 2) = 1.2153;
      rxnConstantTable(4, 3) = -11.457;
      rxnConstantTable(4, 4) = -0.009444;
      rxnConstantTable(5, 0) = 1.4766;
      rxnConstantTable(5, 1) = 1.6291;
      rxnConstantTable(5, 2) = 1.2153;
      rxnConstantTable(5, 3) = -11.457;
      rxnConstantTable(5, 4) = -0.009444;
    }
  }
}
