/*!
 * \file CNEMONumerics.hpp
 * \brief Base class template NEMO numerics.
 * \author C. Garbacz, W. Maier, S. R. Copeland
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

#include "../CNumerics.hpp"
#include "../../fluid/CNEMOGas.hpp"
#include "../../fluid/CMutationTCLib.hpp"
#include "../../fluid/CSU2TCLib.hpp"
#include "../../../../Common/include/toolboxes/geometry_toolbox.hpp"

/*!
 * \class CNEMONumerics
 * \brief Base class template NEMO numerics.
 * \author C. Garbacz., W. Maier
 */
class CNEMONumerics : public CNumerics {
public:
  bool implicit, ionization;
  su2double *rhosI, *rhosJ;
  su2double velocityI[MAXNDIM] = {0.0}, velocityJ[MAXNDIM] = {0.0};
  su2double eVeI, eVeJ;
  su2double rhoCvtrI, rhoCvtrJ;
  su2double rhoCvveI, rhoCvveJ;
  su2double projVelocityI, projVelocityJ;
  unsigned short nPrimVar, nPrimVarGrad;

  su2double* flux = nullptr;            /*!< \brief The flux / residual across the edge. */
  su2double** jacobianI = nullptr;
  su2double** jacobianJ = nullptr;

  unsigned short nSpecies, nHeavy, nEl; /*!< \brief Number of species present in plasma */

  /*--- Graidents w.r.t. conservative variables. ---*/
  su2double *dPdUI, *dPdUJ;
  su2double *dTdUI, *dTdUJ;
  su2double *dTvedUI, *dTvedUJ;
  su2double gammaI, gammaJ;

  su2double *eveI, *eveJ, *cvveI, *cvveJ;

  unsigned short rhosIndex, tIndex, tveIndex, velIndex, pIndex,
  rhoIndex, hIndex, aIndex, rhocvtrIndex, rhocvveIndex,
  lamViscIndex, eddyViscIndex;

  CNEMOGas *fluidmodel;

  /*!
   * \brief Constructor of the class.
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] valNPrimVar - Number of primitive variables of the problem.
   * \param[in] valNPrimVarGrad - Number of primitive grad. variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CNEMONumerics(unsigned short valNDim, unsigned short valNVar,
                unsigned short valNPrimVar,
                unsigned short valNPrimVarGrad,
                const CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CNEMONumerics(void) override;

  /*!
   * \Overload
   * \brief Compute the projected inviscid flux vector.
   * \param[in] valU - Pointer to the conserved variables.
   * \param[in] valV - Pointer to the primitive variables.
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   * \param[out] projFlux - Pointer to the projected flux.
   */
  void GetInviscidProjFlux(const su2double *valU, const su2double *valV,
                           const su2double *valNormal, su2double *projFlux);

  /*!
   * \overload
   * \brief Compute the projection of the inviscid Jacobian matrices for the two-temperature model.
   * \param[in] valU - Vector conserved variables.
   * \param[in] v - Vector of primitive variables.
   * \param[in] dPdU - Vector of partial derivatives of pressure w.r.t. conserved vars.
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   * \param[in] scale - Scale of the projection.
   * \param[out] projJacTensor - Pointer to the projected inviscid Jacobian.
   */
  void GetInviscidProjJac(const su2double *valU, const su2double *v, const su2double *dPdU,
                          const su2double *valNormal, const su2double scale,
                          su2double **projJacTensor);

  /*!
   * \brief Compute the projection of the viscous fluxes into a direction.
   * \param[in] primvar - Primitive variables.
   * \param[in] gradprimvar - Gradient of Primitive Variables.
   * \param[in] eve - Virbational-Electronical Energy.
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   * \param[in] diffusioncoeff - Disffusion Coefficient.
   * \param[in] lamViscosity - Laminar Viscosity
   * \param[in] eddyViscosity - Eddy Viscosity
   * \param[in] val_thermal_conductivity - Thermal conductivity.
   * \param[in] val_thermal_conductivity_ve - Thermal conductivity of Vibe-Elec modes.
   * \param[in] config - Definition of the particular problem.
   */
  void GetViscousProjFlux(const su2double *primvar,
                          const su2double* const* gradprimvar,
                          su2double *eve,
                          const su2double *valNormal,
                          const su2double *diffusioncoeff,
                          su2double lamViscosity,
                          su2double eddyViscosity,
                          su2double thermConductivity,
                          su2double thermConductivityVe,
                          const CConfig *config);

  /*!
   * \brief Staging function to compute viscous Jacobians.
   * \param[in] valMeanPrimVar - Mean value of the primitive variables.
   * \param[in] val_Mean_SecVar - Mean value of the secondary variables.
   * \param[in] valLaminarViscosity - Value of the laminar viscosity.
   * \param[in] valEddyViscosity - Value of the eddy viscosity.
   * \param[in] valThermalConductivity - Value of the thermal conductivity.
   * \param[in] val_heat_capacity_cp - Value of the specific heat at constant pressure.
   * \param[in] valDistIj - Distance between the points.
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   * \param[in] valDS - Area of the face between two nodes.
   * \param[in] val_Proj_Visc_Flux - Pointer to the projected viscous flux.
   * \param[out] val_Proj_Jac_Tensor_i - Pointer to the projected viscous Jacobian at point i.
   * \param[out] val_Proj_Jac_Tensor_j - Pointer to the projected viscous Jacobian at point j.
   */
  void GetViscousProjJacs(const su2double *valMeanPrimVar,
                          su2double *valMeanEve, const su2double *valMeanCvve,
                          const su2double *valDiffusionCoeff, su2double valLaminarViscosity,
                          su2double valEddyViscosity, su2double valThermalConductivity,
                          su2double valThermalConductivityVe,
                          su2double valDistIj,
                          const su2double *valNormal,
                          su2double valDS, const su2double *valFv,
                          su2double **valJacI, su2double **valJacJ,
                          const CConfig *config);

  /*!
   * \brief TSL-Approximation of Viscous NS Jacobians for arbitrary equations of state.
   */
  template <unsigned short NVAR, unsigned short NSPECIES>
  void ComputeViscousJacsImpl(const su2double *meanPrimVar,
                               su2double *meanEve,
                               const su2double *meanCvve,
                               const su2double *diffusionCoeff,
                               su2double laminarViscosity,
                               su2double eddyViscosity,
                               su2double thermalConductivity,
                               su2double thermalConductivityVe,
                               su2double distIj, const su2double *valNormal,
                               su2double dS, const su2double *fv,
                               su2double **jacI, su2double **jacJ,
                               const CConfig *config){

    /*--- Initialize matrices ---*/
    Matrix<NVAR, NVAR> dFdVi, dFdVj, dVdUi, dVdUj;

    /*--- Need to avoid size of 1 otherwise the type becomes a vector (without [i][j]). ---*/
    constexpr unsigned short nSpeciesDummy = (NSPECIES == 1) ? 2 : NSPECIES;
    Matrix<nSpeciesDummy, nSpeciesDummy> dJdrI, dJdrJ;
    Matrix<1,NSPECIES> ys, ysI, ysJ;

    /*--- Play tricks on the compiler, in static mode use NVAR from the template, in dynamic mode
          use nVar from the class or from the arguments. ---*/
    const auto nVar = (NVAR != DYNAMIC_SIZE) ? NVAR : this->nVar;
    const auto nSpecies = (NSPECIES != DYNAMIC_SIZE) ? NSPECIES : this->nSpecies;

    /*--- Deduce nDim from the other variables to allow the compiler to also unroll the loops over nDim. ---*/
    const auto nDim = nVar - nSpecies - 2;

    // Allocate and initialize, for the static case the compiler optimizes this away.
    dFdVi.resize(nVar, nVar) = su2double(0.0);
    dFdVj.resize(nVar, nVar) = su2double(0.0);
    dVdUi.resize(nVar, nVar) = su2double(0.0);
    dVdUj.resize(nVar, nVar) = su2double(0.0);
    if (NSPECIES == DYNAMIC_SIZE) {
      dJdrI.resize(nSpecies,nSpecies) = su2double(0.0);
      dJdrJ.resize(nSpecies,nSpecies) = su2double(0.0);
      ys.resize(1,nSpecies) = su2double(0.0);
      ysI.resize(1,nSpecies) = su2double(0.0);
      ysJ.resize(1,nSpecies) = su2double(0.0);
    }

    /*--- Calculate preliminary geometric quantities ---*/
    su2double dij = distIj;
    su2double theta = GeometryToolbox::SquaredNorm(nDim, valNormal);

    /*--- Rename for convenience ---*/
    su2double rhoI = vI[rhoIndex];
    su2double rhoJ = vJ[rhoIndex];
    su2double t   = meanPrimVar[tIndex];
    su2double tve = meanPrimVar[tveIndex];
    su2double mu  = laminarViscosity;
    su2double ktr = thermalConductivity;
    su2double kve = thermalConductivityVe;
    su2double ruSI= UNIVERSAL_GAS_CONSTANT;
    su2double ru  = 1000.0*ruSI;
    const auto& ds  = diffusionCoeff;
    const auto& hs = fluidmodel->ComputeSpeciesEnthalpy(t, tve, meanEve);
    const auto& cvtr = fluidmodel->GetSpeciesCvTraRot();
    const auto& ms = fluidmodel->GetSpeciesMolarMass();

    /*--- Calculate useful diffusion parameters ---*/
    // Mass fraction and summation of diffusion fluxes
    su2double sumY = 0.0;
    su2double sumYI = 0.0;
    su2double sumYJ = 0.0;
    for (auto iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
      ys[iSpecies]   = meanPrimVar[rhosIndex+iSpecies];
      ysI[iSpecies] = vI[rhosIndex+iSpecies]/vI[rhoIndex];
      ysJ[iSpecies] = vJ[rhosIndex+iSpecies]/vJ[rhoIndex];

      sumYI += ds[iSpecies]*theta/dij*ysI[iSpecies];
      sumYJ += ds[iSpecies]*theta/dij*ysJ[iSpecies];
      sumY   += ds[iSpecies]*theta/dij*(ysJ[iSpecies]-ysI[iSpecies]);
    }

    su2double vel[MAXNDIM];
    for (auto iDim = 0; iDim < nDim; iDim++)
      vel[iDim] = meanPrimVar[velIndex+iDim];

    for (auto iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
      for (auto jSpecies  = 0; jSpecies < nSpecies; jSpecies++) {

        // first term
        dJdrJ[iSpecies][jSpecies] +=  0.5*(ds[iSpecies]*theta/dij *
                                           (ysJ[iSpecies]*rhoI/rhoJ +
                                            ysI[iSpecies]));
        dJdrI[iSpecies][jSpecies] += -0.5*(ds[iSpecies]*theta/dij *
                                           (ysJ[iSpecies] +
                                            ysI[iSpecies]*rhoJ/rhoI));

        // second term
        dJdrJ[iSpecies][jSpecies] +=
              0.25*(ysI[iSpecies] - rhoI/rhoJ*ysJ[iSpecies])*sumY
            + 0.25*(ysI[iSpecies]+ysJ[iSpecies])*(rhoI+rhoJ)*ds[jSpecies]*theta/(dij*rhoJ)
            - 0.25*(ysI[iSpecies]+ysJ[iSpecies])*(rhoI+rhoJ)*sumYJ/rhoJ;

        dJdrI[iSpecies][jSpecies] +=
              0.25*(-rhoJ/rhoI*ysI[iSpecies]+ysJ[iSpecies])*sumY
            - 0.25*(ysI[iSpecies]+ysJ[iSpecies])*(rhoI+rhoJ)*ds[jSpecies]*theta/(dij*rhoI)
            + 0.25*(ysI[iSpecies]+ysJ[iSpecies])*(rhoI+rhoJ)*sumYI/rhoI;
      }

      // first term
      dJdrJ[iSpecies][iSpecies] += -0.5*ds[iSpecies]*theta/dij*(1+rhoI/rhoJ);
      dJdrI[iSpecies][iSpecies] +=  0.5*ds[iSpecies]*theta/dij*(1+rhoJ/rhoI);

      // second term
      dJdrJ[iSpecies][iSpecies] += 0.25*(1.0+rhoI/rhoJ)*sumY;
      dJdrI[iSpecies][iSpecies] += 0.25*(1.0+rhoJ/rhoI)*sumY;
    }

    /*--- Calculate transformation matrix ---*/
    for (auto iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
      dVdUi[iSpecies][iSpecies] = 1.0;
      dVdUj[iSpecies][iSpecies] = 1.0;
    }
    for (auto iDim = 0; iDim < nDim; iDim++) {
      for (auto iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
        dVdUi[nSpecies+iDim][iSpecies] = -vI[velIndex+iDim]/vI[rhoIndex];
        dVdUj[nSpecies+iDim][iSpecies] = -vJ[velIndex+iDim]/vJ[rhoIndex];
      }
      dVdUi[nSpecies+iDim][nSpecies+iDim] = 1.0/vI[rhoIndex];
      dVdUj[nSpecies+iDim][nSpecies+iDim] = 1.0/vJ[rhoIndex];
    }
    for (auto iVar = 0; iVar < nVar; iVar++) {
      dVdUi[nSpecies+nDim][iVar]   = dTdUI[iVar];
      dVdUj[nSpecies+nDim][iVar]   = dTdUJ[iVar];
      dVdUi[nSpecies+nDim+1][iVar] = dTvedUI[iVar];
      dVdUj[nSpecies+nDim+1][iVar] = dTvedUJ[iVar];
    }

    if (nDim == 2) {

      /*--- Geometry parameters ---*/
      su2double thetax = theta + valNormal[0]*valNormal[0]/3.0;
      su2double thetay = theta + valNormal[1]*valNormal[1]/3.0;
      su2double etaz   = valNormal[0]*valNormal[1]/3.0;
      su2double pix    = mu/dij * (thetax*vel[0] + etaz*vel[1]  );
      su2double piy    = mu/dij * (etaz*vel[0]   + thetay*vel[1]);

      /*--- Populate primitive Jacobian ---*/

      // X-momentum
      dFdVj[nSpecies][nSpecies]     = mu*thetax/dij*dS;
      dFdVj[nSpecies][nSpecies+1]   = mu*etaz/dij*dS;

      // Y-momentum
      dFdVj[nSpecies+1][nSpecies]   = mu*etaz/dij*dS;
      dFdVj[nSpecies+1][nSpecies+1] = mu*thetay/dij*dS;

      // Energy
      dFdVj[nSpecies+2][nSpecies]   = pix*dS;
      dFdVj[nSpecies+2][nSpecies+1] = piy*dS;
      dFdVj[nSpecies+2][nSpecies+2] = ktr*theta/dij*dS;
      dFdVj[nSpecies+2][nSpecies+3] = kve*theta/dij*dS;

      // Vib-el Energy
      dFdVj[nSpecies+3][nSpecies+3] = kve*theta/dij*dS;

      for (auto iVar = 0; iVar < nVar; iVar++)
        for (auto jVar = 0; jVar < nVar; jVar++)
          dFdVi[iVar][jVar] = -dFdVj[iVar][jVar];

      // Common terms
      dFdVi[nSpecies+2][nSpecies]   += 0.5*fv[nSpecies];
      dFdVj[nSpecies+2][nSpecies]   += 0.5*fv[nSpecies];
      dFdVi[nSpecies+2][nSpecies+1] += 0.5*fv[nSpecies+1];
      dFdVj[nSpecies+2][nSpecies+1] += 0.5*fv[nSpecies+1];
      for (auto iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
        dFdVi[nSpecies+2][nSpecies+2] += 0.5*fv[iSpecies]*(ru/ms[iSpecies] +
                                                               cvtr[iSpecies]   );
        dFdVj[nSpecies+2][nSpecies+2] += 0.5*fv[iSpecies]*(ru/ms[iSpecies] +
                                                               cvtr[iSpecies]   );
        dFdVi[nSpecies+2][nSpecies+3] += 0.5*fv[iSpecies]*meanCvve[iSpecies];
        dFdVj[nSpecies+2][nSpecies+3] += 0.5*fv[iSpecies]*meanCvve[iSpecies];
        dFdVi[nSpecies+3][nSpecies+3] += 0.5*fv[iSpecies]*meanCvve[iSpecies];
        dFdVj[nSpecies+3][nSpecies+3] += 0.5*fv[iSpecies]*meanCvve[iSpecies];
      }

      // Unique terms
      for (auto iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
        for (auto jSpecies = 0; jSpecies < nSpecies; jSpecies++) {
          dFdVj[iSpecies][jSpecies]   += -dJdrJ[iSpecies][jSpecies]*dS;
          dFdVi[iSpecies][jSpecies]   += -dJdrI[iSpecies][jSpecies]*dS;
          dFdVj[nSpecies+2][iSpecies] += -dJdrJ[jSpecies][iSpecies]*hs[jSpecies]*dS;
          dFdVi[nSpecies+2][iSpecies] += -dJdrI[jSpecies][iSpecies]*hs[jSpecies]*dS;
          dFdVj[nSpecies+3][iSpecies] += -dJdrJ[jSpecies][iSpecies]*meanEve[jSpecies]*dS;
          dFdVi[nSpecies+3][iSpecies] += -dJdrI[jSpecies][iSpecies]*meanEve[jSpecies]*dS;
        }
      }

    } //nDim == 2
    else {

      /*--- Geometry parameters ---*/
      su2double thetax = theta + valNormal[0]*valNormal[0]/3.0;
      su2double thetay = theta + valNormal[1]*valNormal[1]/3.0;
      su2double thetaz = theta + valNormal[2]*valNormal[2]/3.0;
      su2double etax   = valNormal[1]*valNormal[2]/3.0;
      su2double etay   = valNormal[0]*valNormal[2]/3.0;
      su2double etaz   = valNormal[0]*valNormal[1]/3.0;
      su2double pix    = mu/dij * (thetax*vel[0] + etaz*vel[1]   + etay*vel[2]  );
      su2double piy    = mu/dij * (etaz*vel[0]   + thetay*vel[1] + etax*vel[2]  );
      su2double piz    = mu/dij * (etay*vel[0]   + etax*vel[1]   + thetaz*vel[2]);

      /*--- Populate primitive Jacobian ---*/

      // X-momentum
      dFdVj[nSpecies][nSpecies]     = mu*thetax/dij*dS;
      dFdVj[nSpecies][nSpecies+1]   = mu*etaz/dij*dS;
      dFdVj[nSpecies][nSpecies+2]   = mu*etay/dij*dS;

      // Y-momentum
      dFdVj[nSpecies+1][nSpecies]   = mu*etaz/dij*dS;
      dFdVj[nSpecies+1][nSpecies+1] = mu*thetay/dij*dS;
      dFdVj[nSpecies+1][nSpecies+2] = mu*etax/dij*dS;

      // Z-momentum
      dFdVj[nSpecies+2][nSpecies]   = mu*etay/dij*dS;
      dFdVj[nSpecies+2][nSpecies+1] = mu*etax/dij*dS;
      dFdVj[nSpecies+2][nSpecies+2] = mu*thetaz/dij*dS;

      // Energy
      dFdVj[nSpecies+3][nSpecies]   = pix*dS;
      dFdVj[nSpecies+3][nSpecies+1] = piy*dS;
      dFdVj[nSpecies+3][nSpecies+2] = piz*dS;
      dFdVj[nSpecies+3][nSpecies+3] = ktr*theta/dij*dS;
      dFdVj[nSpecies+3][nSpecies+4] = kve*theta/dij*dS;

      // Vib.-el energy
      dFdVj[nSpecies+4][nSpecies+4] = kve*theta/dij*dS;

      for (auto iVar = 0; iVar < nVar; iVar++)
        for (auto jVar = 0; jVar < nVar; jVar++)
          dFdVi[iVar][jVar] = -dFdVj[iVar][jVar];

      // Common terms
      for (auto iDim = 0; iDim < nDim; iDim++) {
        dFdVi[nSpecies+3][nSpecies+iDim]   += 0.5*fv[nSpecies+iDim];
        dFdVj[nSpecies+3][nSpecies+iDim]   += 0.5*fv[nSpecies+iDim];
      }
      for (auto iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
        dFdVi[nSpecies+3][nSpecies+3] += 0.5*fv[iSpecies]*(ru/ms[iSpecies] +
                                                               cvtr[iSpecies]   );
        dFdVj[nSpecies+3][nSpecies+3] += 0.5*fv[iSpecies]*(ru/ms[iSpecies] +
                                                               cvtr[iSpecies]   );
        dFdVi[nSpecies+3][nSpecies+4] += 0.5*fv[iSpecies]*meanCvve[iSpecies];
        dFdVj[nSpecies+3][nSpecies+4] += 0.5*fv[iSpecies]*meanCvve[iSpecies];
        dFdVi[nSpecies+4][nSpecies+4] += 0.5*fv[iSpecies]*meanCvve[iSpecies];
        dFdVj[nSpecies+4][nSpecies+4] += 0.5*fv[iSpecies]*meanCvve[iSpecies];
      }

      // Unique terms
      for (auto iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
        for (auto jSpecies = 0; jSpecies < nSpecies; jSpecies++) {
          dFdVj[iSpecies][jSpecies]   += -dJdrJ[iSpecies][jSpecies]*dS;
          dFdVi[iSpecies][jSpecies]   += -dJdrI[iSpecies][jSpecies]*dS;
          dFdVj[nSpecies+3][iSpecies] += -dJdrJ[jSpecies][iSpecies]*hs[jSpecies]*dS;
          dFdVi[nSpecies+3][iSpecies] += -dJdrI[jSpecies][iSpecies]*hs[jSpecies]*dS;
          dFdVj[nSpecies+4][iSpecies] += -dJdrJ[jSpecies][iSpecies]*meanEve[jSpecies]*dS;
          dFdVi[nSpecies+4][iSpecies] += -dJdrI[jSpecies][iSpecies]*meanEve[jSpecies]*dS;
        }
      }

    } // nDim == 3

    /*--- dFv/dUij = dFv/dVij * dVij/dUij ---*/
    for (auto iVar = 0; iVar < nVar; iVar++)
      for (auto jVar = 0; jVar < nVar; jVar++)
        for (auto kVar = 0; kVar < nVar; kVar++) {
          jacI[iVar][jVar] += dFdVi[iVar][kVar]*dVdUi[kVar][jVar];
          jacJ[iVar][jVar] += dFdVj[iVar][kVar]*dVdUj[kVar][jVar];
        }
  }
  /*--- Template matrix creation for code optimization ---*/
  template <int nRows, int nCols>
  using Matrix = C2DContainer<unsigned short, su2double, StorageType::RowMajor, 8, nRows, nCols>;

  /*!
   * \overload
   * \brief Computation of the matrix P, this matrix diagonalizes the conservative Jacobians
   *        in the form $P^{-1}(A.Normal)P=Lambda$.
   * \param[in] u - Vector of conserved variables (really only need rhoEve)
   * \param[in] v - Vector of primitive variables
   * \param[in] dPdU - Vector of derivatives of pressure w.r.t. conserved vars.
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   * \param[in] l - Tangential vector to face.
   * \param[in] m - Tangential vector to face (mutually orthogonal to val_normal & l).
   * \param[out] val_invp_tensor - Pointer to inverse of the P matrix.
   */
  void GetPMatrix(const su2double *u, const su2double *v, const su2double *dPdU,
                  const su2double *valNormal, const su2double *l, const su2double *m,
                  su2double **pTensor) const;

  /*!
   * \overload
   * \brief Computation of the matrix P^{-1}, this matrix diagonalizes the conservative Jacobians
   *        in the form $P^{-1}(A.Normal)P=Lambda$.
   * \param[in] u - Vector of conserved variables.
   * \param[in] v - Vector of primitive variables.
   * \param[in] dPdU - Vector of derivatives of pressure w.r.t. conserved variables
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   * \param[in] l - Tangential vector to face.
   * \param[in] m - Tangential vector to face (mutually orthogonal to val_normal & l).
   * \param[out] invpTensor - Pointer to inverse of the P matrix.
   */
  void GetPMatrix_inv(const su2double *u, const su2double *v, const su2double *dPdU,
                      const su2double *valNormal, const su2double *l, const su2double *m,
                      su2double **invpTensor) const;


  /*!
   * \brief Set the pressure derivatives.
   * \param[in] valDPdUI - pressure derivatives at i.
   * \param[in] valDPdUJ - pressure derivatives at j.
   */
  inline void SetdPdU(su2double *valDPdUI, su2double *valDPdUJ)       final { dPdUI = valDPdUI; dPdUJ = valDPdUJ; }

  /*!
   * \brief Set the temperature derivatives.
   * \param[in] valDTdUI - temperature derivatives at i.
   * \param[in] valDTdUJ - temperature derivatives at j.
   */
  inline void SetdTdU(su2double *valDTdUI, su2double *valDTdUJ)       final { dTdUI = valDTdUI; dTdUJ = valDTdUJ; }

  /*!
   * \brief Set the vib-el temperature derivatives.
   * \param[in] valDTvedUI - t_ve derivatives at i.
   * \param[in] valDTvedUJ - t_ve derivatives at j.
   */
  inline void SetdTvedU(su2double *valDTvedUI, su2double *valDTvedUJ) final { dTvedUI = valDTvedUI; dTvedUJ = valDTvedUJ; }

  /*!
   * \brief Set the vib-el energy.
   * \param[in] valEveI - vib-el energy at i.
   * \param[in] valEveJ - vib-el energy at j.
   */
  inline void SetEve(su2double *valEveI, su2double *valEveJ)          final {eveI = valEveI; eveJ = valEveJ; }

  /*!
   * \brief Set the Cvve.
   * \param[in] valCvveI - cvve at i.
   * \param[in] valCvveJ - cvve at j.
   */
  inline void SetCvve(su2double *valCvveI, su2double *valCvveJ)       final {cvveI = valCvveI; cvveJ = valCvveJ; }

  /*!
   * \brief Set the ratio of specific heats.
   * \param[in] valGammaI - Gamma at i.
   * \param[in] valGammaJ - Gamma at j.
   */
  inline void SetGamma(su2double valGammaI, su2double valGammaJ)      final {gammaI = valGammaI; gammaJ = valGammaJ; }

};
