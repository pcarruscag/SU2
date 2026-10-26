/*!
 * \file CNumerics.hpp
 * \brief Declaration of the base numerics class, the
 *        implementation is in the CNumerics.cpp file.
 * \author F. Palacios, T. Economon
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

#include <cmath>
#include <iostream>
#include <limits>
#include <cstdlib>

#include "../../../Common/include/CConfig.hpp"
#include "../../../Common/include/linear_algebra/blas_structure.hpp"
#include "../../../Common/include/toolboxes/geometry_toolbox.hpp"

class CElement;
class CFluidModel;

/*!
 * \class CNumerics
 * \brief Class for defining the numerical methods.
 * \author F. Palacios, T. Economon
 */
class CNumerics {
protected:
  static constexpr size_t MAXNDIM = 3; /*!< \brief Max number of space dimensions, used in some static arrays. */

  unsigned short nDim, nVar;  /*!< \brief Number of dimensions and variables. */
  su2double gamma;            /*!< \brief Fluid's Gamma constant (ratio of specific heats). */
  su2double gammaMinusOne;  /*!< \brief Fluids's Gamma - 1.0  . */
  su2double minf;             /*!< \brief Free stream Mach number . */
  su2double gasConstant;     /*!< \brief Gas constant. */
  su2double prandtlTurb;     /*!< \brief Turbulent Prandtl's number. */
  su2double massFlux;         /*!< \brief Mass flux across edge. */
  su2double
  *projFluxTensor;  /*!< \brief Flux tensor projected in a direction. */
  su2double **tau;    /*!< \brief Viscous stress tensor. */
  const su2double delta [3][3] = {{1.0, 0.0, 0.0},{0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}; /*!< \brief Identity matrix. */
  const su2double
  *diffusionCoeffI, /*!< \brief Species diffusion coefficients at point i. */
  *diffusionCoeffJ, /*!< \brief Species diffusion coefficients at point j. */
  *chemicalSourceTermI,     /*!< \brief Chemical source terms of the species at the point. */
  *chemicalSourceJacobianI; /*!< \brief Derivative of the chemical source terms w.r.t. the conserved species variables. */
  su2double
  laminarViscosityI,   /*!< \brief Laminar viscosity at point i. */
  laminarViscosityJ;   /*!< \brief Laminar viscosity at point j. */
  su2double
  thermalConductivityI,    /*!< \brief Thermal conductivity at point i. */
  thermalConductivityJ,    /*!< \brief Thermal conductivity at point j. */
  thermalConductivityVeI, /*!< \brief vibrational-electronic Thermal conductivity at point i. */
  thermalConductivityVeJ, /*!< \brief vibrational-electronic Thermal conductivity at point j. */
  cpI,               /*!< \brief Cp at point i. */
  cpJ;               /*!< \brief Cp at point j. */
  su2double
  eddyViscosityI,  /*!< \brief Eddy viscosity at point i. */
  eddyViscosityJ;  /*!< \brief Eddy viscosity at point j. */
  su2double
  turbKeI,  /*!< \brief Turbulent kinetic energy at point i. */
  turbKeJ;  /*!< \brief Turbulent kinetic energy at point j. */
  su2double
  intermittencyEffI, /*!< \brief effective intermittency at point i. */
  intermittencyI; /*!< \brief intermittency at point i. */
  su2double
  pressureI,  /*!< \brief Pressure at point i. */
  pressureJ;  /*!< \brief Pressure at point j. */
  su2double
  densityI,  /*!< \brief Density at point i. */
  densityJ;  /*!< \brief Density at point j. */
  su2double
  densityIncI,  /*!< \brief Incompressible density at point i. */
  densityIncJ;  /*!< \brief Incompressible density at point j. */
  su2double
  betaInc2I,  /*!< \brief Beta incompressible at point i. */
  betaInc2J;  /*!< \brief Beta incompressible at point j. */
  su2double
  lambdaI,  /*!< \brief Spectral radius at point i. */
  lambdaJ;  /*!< \brief Spectral radius at point j. */
  su2double
  soundSpeedI,  /*!< \brief Sound speed at point i. */
  soundSpeedJ;  /*!< \brief Sound speed at point j. */
  su2double
  enthalpyI,  /*!< \brief Enthalpy at point i. */
  enthalpyJ;  /*!< \brief Enthalpy at point j. */
  su2double
  distI,  /*!< \brief Distance of point i to the nearest wall. */
  distJ;  /*!< \brief Distance of point j to the nearest wall. */
  const su2double
  *undLaplI,  /*!< \brief Undivided laplacians at point i. */
  *undLaplJ;  /*!< \brief Undivided laplacians at point j. */
  su2double
  sensorI,  /*!< \brief Pressure sensor at point i. */
  sensorJ;  /*!< \brief Pressure sensor at point j. */
  const su2double
  *gridVelI,  /*!< \brief Grid velocity at point i. */
  *gridVelJ;  /*!< \brief Grid velocity at point j. */
  const su2double
  *uI,           /*!< \brief Vector of conservative variables at point i. */
  *uJ;           /*!< \brief Vector of conservative variables at point j. */
  const su2double
  *vI,     /*!< \brief Vector of primitive variables at point i. */
  *vJ;     /*!< \brief Vector of primitive variables at point j. */
  const su2double
  *sI,     /*!< \brief Vector of secondary variables at point i. */
  *sJ;     /*!< \brief Vector of secondary variables at point j. */
  const su2double
  *psiI,    /*!< \brief Vector of adjoint variables at point i. */
  *psiJ;    /*!< \brief Vector of adjoint variables at point j. */
  const su2double
  *scalarVarI,   /*!< \brief Vector of scalar variables at point i. */
  *scalarVarJ;   /*!< \brief Vector of scalar variables at point j. */
  su2double
  heatFluxDiffusion;   /*!< \brief Heat flux due to enthalpy diffusion for multicomponent. */
  su2double
  jacHeatFluxDiffusion;   /*!< \brief Heat flux jacobian due to enthalpy diffusion for multicomponent. */
  const su2double
  *transVarI,  /*!< \brief Vector of turbulent variables at point i. */
  *transVarJ;  /*!< \brief Vector of turbulent variables at point j. */
  const su2double
  *turbPsiI,  /*!< \brief Vector of adjoint turbulent variables at point i. */
  *turbPsiJ;  /*!< \brief Vector of adjoint turbulent variables at point j. */
  CMatrixView<const su2double>
  consVarGradI,  /*!< \brief Gradient of conservative variables at point i. */
  consVarGradJ,  /*!< \brief Gradient of conservative variables at point j. */
  consVarGrad,    /*!< \brief Gradient of conservative variables which is a scalar. */
  primVarGradI,  /*!< \brief Gradient of primitive variables at point i. */
  primVarGradJ,  /*!< \brief Gradient of primitive variables at point j. */
  psiVarGradI,   /*!< \brief Gradient of adjoint variables at point i. */
  psiVarGradJ,   /*!< \brief Gradient of adjoint variables at point j. */
  scalarVarGradI,  /*!< \brief Gradient of scalar variables at point i. */
  scalarVarGradJ,  /*!< \brief Gradient of scalar variables at point j. */
  transVarGradI, /*!< \brief Gradient of turbulent variables at point i. */
  transVarGradJ, /*!< \brief Gradient of turbulent variables at point j. */
  turbPsiGradI,  /*!< \brief Gradient of adjoint turbulent variables at point i. */
  turbPsiGradJ,  /*!< \brief Gradient of adjoint turbulent variables at point j. */
  auxVarGradI,   /*!< \brief Gradient of an auxiliary variable at point i. */
  auxVarGradJ;   /*!< \brief Gradient of an auxiliary variable at point i. */
  su2double
  localGridLengthI; /*!< \brief Local grid length at point i. */
  const su2double *radVarSource;  /*!< \brief Source term from the radiative heat transfer equation. */
  const su2double
  *coordI,      /*!< \brief Cartesians coordinates of point i. */
  *coordJ;      /*!< \brief Cartesians coordinates of point j. */
  unsigned short
  neighborI,  /*!< \brief Number of neighbors of the point i. */
  neighborJ;  /*!< \brief Number of neighbors of the point j. */
  const su2double *normal = nullptr;      /*!< \brief Normal vector, its norm is the area of the face. */
  su2double unitNormal[MAXNDIM] = {0.0};  /*!< \brief Unitary normal vector. */
  su2double
  timeStep,    /*!< \brief Time step useful in dual time method. */
  area,        /*!< \brief Area of the face i-j. */
  volume,      /*!< \brief Volume of the control volume around point i. */
  avgVolume;    /*!< \brief Average of the control Volume around point i for vorticity confinement parameter correction */
  su2double vel2Inf;     /*!< \brief value of the square of freestream speed. */
  const su2double
  *windGustI,  /*!< \brief Wind gust at point i. */
  *windGustJ;  /*!< \brief Wind gust at point j. */
  const su2double *vorticityI, *vorticityJ;    /*!< \brief Vorticity. */
  su2double strainMagI, strainMagJ;      /*!< \brief Strain rate magnitude. */
  su2double dissipationI, dissipationJ;  /*!< \brief Dissipation. */
  su2double dissipationIj;
  su2double roughnessI = 0.0,             /*!< \brief Roughness of the wall nearest to point i. */
  roughnessJ = 0.0;                       /*!< \brief Roughness of the wall nearest to point j. */

  su2double meanPerturbedRSM[3][3];   /*!< \brief Perturbed Reynolds stress tensor  */
  su2double stochReynStress[3][3] = {{0.0}}; /*!< \brief Stochastic contribution to Reynolds stress tensor for Backscatter Model. */
  su2double stochSource[3] = {0.0}; /*!< \brief Source term for Langevin equations in Stochastic Backscatter Model. */
  su2double
  stochVarI[3] = {0.0}, /*!< \brief Stochastic variables at point i for Stochastic Backscatter Model. */
  stochVarJ[3] = {0.0}; /*!< \brief Stochastic variables at point j for Stochastic Backscatter Model. */
  su2double
  lesModeI = 0.0, /*!< \brief LES sensor at point i for hybrid RANS-LES methods. */
  lesModeJ = 0.0; /*!< \brief LES sensor at point j for hybrid RANS-LES methods. */
  int8_t
  sbsInBoxI = 0; /*!< \brief Sensor to assess if point i lies inside the box where the Stochastic Backscatter Model is active. */
  SSTParsedOptions sstParsedOptions; /*!< \brief additional options for the SST turbulence model */
  unsigned short eigValComp;    /*!< \brief Component towards which perturbation is perfromed */
  su2double uqDeltaB;           /*!< \brief Magnitude of perturbation */
  su2double uqUrlx;              /*!< \brief Under-relaxation factor for numerical stability */
  bool uqPermute;                /*!< \brief Flag for eigenvector permutation */

  bool nemo;                      /*!< \brief Flag for NEMO problems  */

  bool energyMulticomponent = false; /*!< \brief Flag for multicomponent and reacting flow  */

  bool boundedScalar = false;    /*!< \brief Flag for bounded scalar problem */

public:
  /*!
   * \brief Return type used in some "ComputeResidual" overloads to give a
   * const-view of the internally stored flux vector and Jacobians to the outside.
   * \note The default template params make this an "all const" object, it cannot
   * change after instantiation, nor can it be used to change the data.
   */
  template<class Vector_t = const su2double*,
           class Matrix_t = const Vector_t*>
  struct ResidualType {
    const Vector_t residual;
    const Matrix_t jacobianI;
    const Matrix_t jacobianJ;

    ResidualType() = delete;

    ResidualType(const Vector_t& res, const Matrix_t& jacI, const Matrix_t& jacJ) :
      residual(res), jacobianI(jacI), jacobianJ(jacJ) { }

    /*!
     * \brief The object can be directly cast to the vector type, this
     * allows discarding the Jacobians when they are not needed.
     */
    operator Vector_t() { return residual; }

    su2double operator[] (unsigned long idx) const { return residual[idx]; }
  };

  /*!
   * \brief Constructor of the class.
   */
  CNumerics(void);

  /*!
   * \overload
   * \param[in] valNDim - Number of dimensions of the problem.
   * \param[in] valNVar - Number of variables of the problem.
   * \param[in] config - Definition of the particular problem.
   */
  CNumerics(unsigned short valNDim, unsigned short valNVar, const CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  virtual ~CNumerics(void);

  /*!
   * \brief Set the time step.
   * \param[in] timestep - Value of the time step.
   */
  inline void SetTimeStep(su2double timestep) { timeStep = timestep;}

  /*!
   * \brief Set the freestream velocity square.
   * \param[in] SetVelocity2_Inf - Value of the square of the freestream velocity.
   */
  inline void SetVelocity2Inf(su2double velocity2) { vel2Inf = velocity2; }

  /*!
   * \brief Set the value of the vorticity
   * \param[in] val_vorticity - Value of the vorticity.
   */
  void SetVorticity(const su2double *valVorticityI, const su2double *valVorticityJ) {
    vorticityI = valVorticityI;
    vorticityJ = valVorticityJ;
  }

  /*!
   * \brief Set the value of the rate of strain magnitude.
   * \param[in] val_StrainMag_i - Value of the magnitude of rate of strain at point i.
   * \param[in] val_StrainMag_j - Value of the magnitude of rate of strain at point j.
   */
  void SetStrainMag(su2double strainmagI, su2double strainmagJ) {
    strainMagI = strainmagI;
    strainMagJ = strainmagJ;
  }

  /*!
   * \brief Set the value of the conservative variables.
   * \param[in] ui - Value of the conservative variable at point i.
   * \param[in] uj - Value of the conservative variable at point j.
   */
  inline void SetConservative(const su2double *ui, const su2double *uj) {
    uI = ui;
    uJ = uj;
  }

  /*!
   * \brief Set the value of the primitive variables.
   * \param[in] vi - Value of the primitive variable at point i.
   * \param[in] vj - Value of the primitive variable at point j.
   */
  inline void SetPrimitive(const su2double *vi, const su2double *vj) {
    vI = vi;
    vJ = vj;
  }

  /*!
   * \brief Set the value of the primitive variables.
   * \param[in] val_v_i - Value of the primitive variable at point i.
   * \param[in] val_v_j - Value of the primitive variable at point j.
   */
  inline void SetSecondary(const su2double *si, const su2double *sj) {
    sI = si;
    sJ = sj;
  }

  /*!
   * \brief Set the gradient of the conservative variables.
   * \param[in] consvarGradI - Gradient of the conservative variable at point i.
   * \param[in] consvarGradJ - Gradient of the conservative variable at point j.
   */
  inline void SetConsVarGradient(CMatrixView<const su2double> consvarGradI,
                                 CMatrixView<const su2double> consvarGradJ) {
    consVarGradI = consvarGradI;
    consVarGradJ = consvarGradJ;
  }

  /*!
   * \brief Set the gradient of the conservative variables.
   * \param[in] consvarGrad - Gradient of the conservative variable which is a scalar.
   */
  inline void SetConsVarGradient(CMatrixView<const su2double> consvarGrad) { consVarGrad = consvarGrad; }

  /*!
   * \brief Set the gradient of the primitive variables.
   * \param[in] primvarGradI - Gradient of the primitive variable at point i.
   * \param[in] primvarGradJ - Gradient of the primitive variable at point j.
   */
  void SetPrimVarGradient(CMatrixView<const su2double> primvarGradI,
                          CMatrixView<const su2double> primvarGradJ) {
    primVarGradI = primvarGradI;
    primVarGradJ = primvarGradJ;
  }

  /*!
   * \brief Set the value of the adjoint variable.
   * \param[in] valPsiI - Value of the adjoint variable at point i.
   * \param[in] valPsiJ - Value of the adjoint variable at point j.
   */
  inline void SetAdjointVar(const su2double *valPsiI, const su2double *valPsiJ) {
    psiI = valPsiI;
    psiJ = valPsiJ;
  }

  /*!
   * \brief Set the gradient of the adjoint variables.
   * \param[in] psivarGradI - Gradient of the adjoint variable at point i.
   * \param[in] psivarGradJ - Gradient of the adjoint variable at point j.
   */
  inline void SetAdjointVarGradient(CMatrixView<const su2double> psivarGradI,
                                    CMatrixView<const su2double> psivarGradJ) {
    psiVarGradI = psivarGradI;
    psiVarGradJ = psivarGradJ;
  }

  /*!
   * \brief Set the value of the scalar variable.
   * \param[in] scalarvarI - Value of the scalar variable at point i.
   * \param[in] scalarvarJ - Value of the scalar variable at point j.
   */
  inline void SetScalarVar(const su2double *scalarvarI, const su2double *scalarvarJ) {
    scalarVarI = scalarvarI;
    scalarVarJ = scalarvarJ;
  }

  /*!
   * \brief Set the value of the turbulent variable.
   * \param[in] transvarI - Value of the turbulent variable at point i.
   * \param[in] transvarJ - Value of the turbulent variable at point j.
   */
  inline void SetTransVar(const su2double *transvarI, const su2double *transvarJ) {
    transVarI = transvarI;
    transVarJ = transvarJ;
  }

  /*!
   * \brief Set the gradient of the scalar variables.
   * \param[in] scalarvarGradI - Gradient of the scalar variable at point i.
   * \param[in] scalarvarGradJ - Gradient of the scalar variable at point j.
   */
  inline void SetScalarVarGradient(CMatrixView<const su2double> scalarvarGradI,
                                   CMatrixView<const su2double> scalarvarGradJ) {
    scalarVarGradI = scalarvarGradI;
    scalarVarGradJ = scalarvarGradJ;
  }

  /*!
   * \brief Set the gradient of the turbulent variables.
   * \param[in] val_turbvar_grad_i - Gradient of the turbulent variable at point i.
   * \param[in] val_turbvar_grad_j - Gradient of the turbulent variable at point j.
   */
  inline void SetTransVarGradient(CMatrixView<const su2double> transvarGradI,
                                  CMatrixView<const su2double> transvarGradJ) {
    transVarGradI = transvarGradI;
    transVarGradJ = transvarGradJ;
  }

  /*!
   * \brief Set the value of the turbulent variable.
   * \param[in] val_transvar_i - Value of the turbulent variable at point i.
   */
  inline void SetLocalGridLength(const su2double valLocalGridLengthI) {
    localGridLengthI = valLocalGridLengthI;
  }

  /*!
   * \brief Set the value of the adjoint turbulent variable.
   * \param[in] turbpsivarI - Value of the adjoint turbulent variable at point i.
   * \param[in] turbpsivarJ - Value of the adjoint turbulent variable at point j.
   */
  inline void SetTurbAdjointVar(const su2double *turbpsivarI, const su2double *turbpsivarJ) {
    turbPsiI = turbpsivarI;
    turbPsiJ = turbpsivarJ;
  }

  /*!
   * \brief Set the gradient of the adjoint turbulent variables.
   * \param[in] turbpsivarGradI - Gradient of the adjoint turbulent variable at point i.
   * \param[in] turbpsivarGradJ - Gradient of the adjoint turbulent variable at point j.
   */
  inline void SetTurbAdjointGradient(CMatrixView<const su2double> turbpsivarGradI,
                                     CMatrixView<const su2double> turbpsivarGradJ) {
    turbPsiGradI = turbpsivarGradI;
    turbPsiGradJ = turbpsivarGradJ;
  }

  /*!
   * \brief Compute the mean rate of strain matrix.
   * \details The parameter primvargrad can be e.g. PrimVar_Grad_i or Mean_GradPrimVar.
   * \param[in] nDim - 2 or 3
   * \param[out] rateofstrain - Rate of strain matrix
   * \param[in] velgrad - A velocity gradient matrix.
   * \tparam Mat1 - any type that supports the [][] interface
   * \tparam Mat2 - any type that supports the [][] interface
   */
  template<class Mat1, class Mat2>
  FORCEINLINE static void ComputeMeanRateOfStrainMatrix(size_t nDim, Mat1& rateofstrain, const Mat2& velgrad){

    /* --- Calculate the rate of strain tensor, using mean velocity gradients --- */

    if (nDim == 3) {
      rateofstrain[0][0] = velgrad[0][0];
      rateofstrain[1][1] = velgrad[1][1];
      rateofstrain[2][2] = velgrad[2][2];
      rateofstrain[0][1] = 0.5 * (velgrad[0][1] + velgrad[1][0]);
      rateofstrain[0][2] = 0.5 * (velgrad[0][2] + velgrad[2][0]);
      rateofstrain[1][2] = 0.5 * (velgrad[1][2] + velgrad[2][1]);
      rateofstrain[1][0] = rateofstrain[0][1];
      rateofstrain[2][1] = rateofstrain[1][2];
      rateofstrain[2][0] = rateofstrain[0][2];
    }
    else { // nDim==2
      rateofstrain[0][0] = velgrad[0][0];
      rateofstrain[1][1] = velgrad[1][1];
      rateofstrain[2][2] = 0.0;
      rateofstrain[0][1] = 0.5 * (velgrad[0][1] + velgrad[1][0]);
      rateofstrain[0][2] = 0.0;
      rateofstrain[1][2] = 0.0;
      rateofstrain[1][0] = rateofstrain[0][1];
      rateofstrain[2][1] = rateofstrain[1][2];
      rateofstrain[2][0] = rateofstrain[0][2];
    }
  }

  /*!
   * \brief Compute the stress tensor from the velocity gradients.
   * \details To obtain the Reynolds stress tensor +(u_i' u_j')~, divide the result
   * of this function by (-rho). The argument density is only used if turb_ke is not 0.
   * To select the velocity gradient components from a primitive variable gradient PrimVar_Grad_i,
   * write PrimVar_Grad_i+1.
   * If <code>nDim==2</code>, we use the same formula but only only access the entries [0][0]..[1][1] of
   * stress and velgrad. If <code>reynolds3x3</code> is true, the other non-diagonal entries of stress
   * set to zero, and <code>stress[2][2]</code> to some value.
   * \param[in] nDim - Dimension of the flow problem, 2 or 3
   * \param[out] stress - Stress tensor
   * \param[in] velgrad - A velocity gradient matrix.
   * \param[in] viscosity - Viscosity
   * \param[in] density - Density
   * \param[in] turbKe - Turbulent kinetic energy, for the turbulent stress tensor
   * \param[in] reynolds3x3 - If true, write to the third row and column of stress even if nDim==2.
   * \tparam Mat1 - any type that supports the [][] interface
   * \tparam Mat2 - any type that supports the [][] interface
   */
  template<class Mat1, class Mat2, class Scalar>
  FORCEINLINE static void ComputeStressTensor(size_t nDim, Mat1& stress, const Mat2& velgrad,
                                              Scalar viscosity, Scalar density=0.0,
                                              Scalar turbKe=0.0, bool reynolds3x3=false){
    Scalar divVel = 0.0;
    for (size_t iDim = 0; iDim < nDim; iDim++) {
      divVel += velgrad[iDim][iDim];
    }
    Scalar pTerm = 2./3. * (divVel * viscosity + density * turbKe);

    for (size_t iDim = 0; iDim < nDim; iDim++){
      for (size_t jDim = 0; jDim < nDim; jDim++){
        stress[iDim][jDim] = viscosity * (velgrad[iDim][jDim]+velgrad[jDim][iDim]);
      }
      stress[iDim][iDim] -= pTerm;
    }

    if(reynolds3x3 && nDim==2) { // fill the third row and column of Reynolds stress matrix
      stress[0][2] = stress[1][2] = stress[2][0] = stress[2][1] = 0.0;
      stress[2][2] = -pTerm;
    }
  }

  /*!
   * \brief Add a correction using a Quadratic Constitutive Relation to the stress tensor.
   *
   * See: Spalart, P. R., "Strategies for Turbulence Modelling and Simulation",
   * International Journal of Heat and Fluid Flow, Vol. 21, 2000, pp. 252-263
   *
   * The QCR correction applies to the turbulent (Boussinesq) stresses only.
   * When tau is the total (laminar + turbulent) stress tensor, which is
   * proportional to the total viscosity, the turbulent part is recovered by
   * scaling the correction with turb_fraction = mu_t / (mu_l + mu_t); at a
   * no-slip wall (mu_t = 0) the correction vanishes. Pass 1 only if tau is
   * already the turbulent stress tensor.
   *
   * \param[in] nDim: 2D or 3D.
   * \param[in] gradvel: Velocity gradients.
   * \param[in,out] tau: Shear stress tensor.
   * \param[in] turbFraction: Turbulent share of the viscosity in tau.
   */
  template <class Mat1, class Mat2, class Scalar2>
  FORCEINLINE static void AddQCR(size_t nDim, const Mat1& gradvel, Mat2& tau, Scalar2 turbFraction) {
    using Scalar = typename std::decay<decltype(gradvel[0][0])>::type;

    const Scalar cCr1 = 0.3;

    /*--- Denominator Antisymmetric normalized rotation tensor ---*/

    Scalar factor = 0.0;
    for (size_t iDim = 0; iDim < nDim; iDim++)
      for (size_t jDim = 0; jDim < nDim; jDim++)
        factor += gradvel[iDim][jDim] * gradvel[iDim][jDim];
    factor = 1.0 / sqrt(max(factor,1E-10));

    /*--- Adding the QCR contribution ---*/

    Scalar tauQCR[MAXNDIM][MAXNDIM] = {{0.0}};

    for (size_t iDim = 0; iDim < nDim; iDim++){
      for (size_t jDim = 0; jDim < nDim; jDim++){
        for (size_t kDim = 0; kDim < nDim; kDim++){
          Scalar oIk = (gradvel[iDim][kDim] - gradvel[kDim][iDim]) * factor;
          Scalar oJk = (gradvel[jDim][kDim] - gradvel[kDim][jDim]) * factor;
          tauQCR[iDim][jDim] += oIk * tau[jDim][kDim] + oJk * tau[iDim][kDim];
        }
      }
    }

    for (size_t iDim = 0; iDim < nDim; iDim++)
      for (size_t jDim = 0; jDim < nDim; jDim++)
        tau[iDim][jDim] -= turbFraction * cCr1 * tauQCR[iDim][jDim];
  }

  /*!
   * \brief Perturb the Reynolds stress tensor based on parameters.
   * \param[in] nDim - Dimension of the flow problem, 2 or 3.
   * \param[in] uqEigvalComp - Component 1C 2C 3C.
   * \param[in] valUqPermute - Whether to swap order of eigen vectors.
   * \param[in] valUqDeltaB - Delta_b parameter.
   * \param[in] valUqUrlx - Relaxation factor.
   * \param[in] velgrad - A velocity gradient matrix.
   * \param[in] density - Density.
   * \param[in] viscosity - Eddy viscosity.
   * \param[in] turbKe: Turbulent kinetic energy.
   * \param[out] valMeanPerturbedRSM - Perturbed stress tensor.
   */
  template<class Mat1, class Mat2, class Scalar>
  NEVERINLINE static void ComputePerturbedRSM(size_t nDim, size_t uqEigvalComp, bool valUqPermute, su2double valUqDeltaB,
                                              su2double valUqUrlx, const Mat1& velgrad, Scalar density,
                                              Scalar viscosity, Scalar turbKe, Mat2& valMeanPerturbedRSM) {
    Scalar meanReynoldsStress[3][3] = {{}};
    ComputeStressTensor(nDim, meanReynoldsStress, velgrad, viscosity, density, turbKe, true);
    for (size_t iDim = 0; iDim < 3; iDim++)
      for (size_t jDim = 0; jDim < 3; jDim++)
        meanReynoldsStress[iDim][jDim] /= -density;

    /* --- Calculate anisotropic part of Reynolds Stress tensor --- */

    Scalar aIj[3][3];
    for (size_t iDim = 0; iDim < 3; iDim++) {
      for (size_t jDim = 0; jDim < 3; jDim++) {
        aIj[iDim][jDim] = .5 * meanReynoldsStress[iDim][jDim] / turbKe;
      }
      aIj[iDim][iDim] -= 1.0/3.0;
    }

    /* --- Get ordered eigenvectors and eigenvalues of aIj --- */

    Scalar work[3], eigVec[3][3], eigVal[3];
    CBlasStructure::EigenDecomposition(aIj, eigVec, eigVal, 3, work);

    /* compute convex combination coefficients */
    Scalar c1c = eigVal[2] - eigVal[1];
    Scalar c2c = 2.0 * (eigVal[1] - eigVal[0]);
    Scalar c3c = 3.0 * eigVal[0] + 1.0;

    /* define barycentric traingle corner points */
    Scalar corners[3][2];
    corners[0][0] = 1.0;
    corners[0][1] = 0.0;
    corners[1][0] = 0.0;
    corners[1][1] = 0.0;
    corners[2][0] = 0.5;
    corners[2][1] = 0.866025;

    /* define barycentric coordinates */
    Scalar barycentricCoord[2];
    barycentricCoord[0] = corners[0][0] * c1c + corners[1][0] * c2c + corners[2][0] * c3c;
    barycentricCoord[1] = corners[0][1] * c1c + corners[1][1] * c2c + corners[2][1] * c3c;

    /* component 1C, 2C, 3C, converted to index of the "corners" */
    Scalar newCoord[2];
    newCoord[0] = corners[uqEigvalComp-1][0];
    newCoord[1] = corners[uqEigvalComp-1][1];

    /* calculate perturbed barycentric coordinates */
    barycentricCoord[0] = barycentricCoord[0] + (valUqDeltaB) * (newCoord[0] - barycentricCoord[0]);
    barycentricCoord[1] = barycentricCoord[1] + (valUqDeltaB) * (newCoord[1] - barycentricCoord[1]);

    /* rebuild c1c,c2c,c3c based on perturbed barycentric coordinates */
    c3c = barycentricCoord[1] / corners[2][1];
    c1c = barycentricCoord[0] - corners[2][0] * c3c;
    c2c = 1 - c1c - c3c;

    /* build new anisotropy eigenvalues */
    eigVal[0] = (c3c - 1) / 3.0;
    eigVal[1] = 0.5 *c2c + eigVal[0];
    eigVal[2] = c1c + eigVal[1];

    /* permute eigenvectors if required */
    if (valUqPermute) {
      for (size_t jDim = 0; jDim < 3; jDim++)
        swap(eigVec[0][jDim], eigVec[2][jDim]);
    }

    CBlasStructure::EigenRecomposition(aIj, eigVec, eigVal, 3);

    /* compute perturbed Reynolds stress matrix; using under-relaxation factor (valUqUrlx)*/
    for (size_t iDim = 0; iDim < 3; iDim++) {
      for (size_t jDim = 0; jDim < 3; jDim++) {
        auto deltaIj = (jDim==iDim)? 1.0 : 0.0;
        valMeanPerturbedRSM[iDim][jDim] = 2.0 * turbKe * (aIj[iDim][jDim] + 1.0/3.0 * deltaIj);
        valMeanPerturbedRSM[iDim][jDim] = meanReynoldsStress[iDim][jDim] +
          valUqUrlx*(valMeanPerturbedRSM[iDim][jDim] - meanReynoldsStress[iDim][jDim]);
      }
    }
  }

  /*!
   * \brief Compute a random contribution to the Reynolds stress tensor (Stochastic Backscatter Model).
   * \details See: Kok, Johan C. "A stochastic backscatter model for grey-area mitigation in detached
   * eddy simulations." Flow, Turbulence and Combustion 99.1 (2017): 119-150.
   * \param[in] nDim - Dimension of the flow problem, 2 or 3.
   * \param[in] density - Density.
   * \param[in] tke - Turbulent kinetic energy.
   * \param[in] rndVec - Vector of stochastic variables from Langevin equations.
   * \param[in] cmag - Stochastic backscatter intensity coefficient.
   * \param[out] stochReynStress - Stochastic tensor (to be added to the Reynolds stress tensor).
   */
  template<class Vec, class Mat>
  inline void ComputeStochReynStress(su2double density, su2double tke, const Vec& rndVec,
                                     su2double cmag, Mat& stochReynStress) {

    /* --- Calculate stochastic tensor --- */

    su2double stochLim = 3.0;

    stochReynStress[0][0] =   0.0;
    stochReynStress[1][1] =   0.0;
    stochReynStress[2][2] =   0.0;
    stochReynStress[0][1] = - cmag * density * tke * max(-stochLim, min(stochLim, rndVec[2]));
    stochReynStress[0][2] = + cmag * density * tke * max(-stochLim, min(stochLim, rndVec[1]));
    stochReynStress[1][2] = - cmag * density * tke * max(-stochLim, min(stochLim, rndVec[0]));
    stochReynStress[1][0] = - stochReynStress[0][1];
    stochReynStress[2][0] = - stochReynStress[0][2];
    stochReynStress[2][1] = - stochReynStress[1][2];

  }

  /*!
   * \brief Compute relaxation factor for stochastic source term in momentum equations (Stochastic Backscatter Model).
   * \param[in] config - Definition of the particular problem.
   * \param[out] intensityCoeff - Relaxation factor for backscatter intensity.
   */
  inline su2double ComputeStochRelaxFactor(const CConfig* config) {

    su2double sbsCmag = config->GetSBSParam().sbsCmag;
    su2double intensityCoeff = sbsCmag;
    su2double sbsRelaxFactor = config->GetSBSParam().stochSourceRelax;
    if (sbsRelaxFactor > 0.0) {
      su2double fsVel = config->GetModVelFreeStream();
      su2double reynoldsLength = config->GetLengthReynolds();
      su2double timeScale = reynoldsLength / fsVel;
      unsigned long timeIter = config->GetTimeIter();
      unsigned long restartIter = config->GetRestartIter();
      su2double valTimeStep = config->GetTimeStep();
      su2double currentTime = (timeIter - restartIter) * valTimeStep;
      intensityCoeff = sbsCmag * (1.0 - exp(- currentTime / (timeScale*sbsRelaxFactor)));
    }
    return intensityCoeff;

  }

  /*!
   * \brief Project average gradient onto normal (with or w/o correction) for viscous fluxes of scalar quantities.
   * \param[in] nDim - Dimension of the flow problem, 2 or 3.
   * \param[in] nVar - Number of variables.
   * \param[in] valNormal - Area vector.
   * \param[in] valCoordI - Coordinate of point i.
   * \param[in] valCoordJ - Coordinate of point j.
   * \param[in] gradI - Gradient at point i.
   * \param[in] gradJ - Gradient at point j.
   * \param[in] correct - Correct
   * \param[in] varI - Variable at point i.
   * \param[in] varJ - Variable at point j.
   * \param[out] projNormal - Average gradient projected on normal.
   * \param[out] projCorrected - Corrected gradient projected on normal.
   * \return (Edge_Vector DOT normal) / |Edge_Vector|^2.
   */
  template<class Vec1, class Vec2, class Mat>
  FORCEINLINE static su2double ComputeProjectedGradient(int nDim, int nVar, const Vec1& valNormal,
                                                        const Vec1& valCoordI, const Vec1& valCoordJ,
                                                        const Mat& gradI, const Mat& gradJ,
                                                        bool correct,
                                                        const Vec2& varI, const Vec2& varJ,
                                                        su2double* projNormal,
                                                        su2double* projCorrected) {
    assert(nDim == 2 || nDim == 3);
    nDim = (nDim > 2)? 3 : 2;
    su2double edgeVec[MAXNDIM], distIj2 = 0.0, projVectorIj = 0.0;

    for (int iDim = 0; iDim < nDim; iDim++) {
      edgeVec[iDim] = valCoordJ[iDim] - valCoordI[iDim];
      distIj2 += pow(edgeVec[iDim], 2);
      projVectorIj += edgeVec[iDim] * valNormal[iDim];
    }
    projVectorIj /= max(distIj2,EPS);

    /*--- Mean gradient approximation. ---*/
    for (int iVar = 0; iVar < nVar; iVar++) {
      projNormal[iVar] = 0.0;
      su2double edgeProj = 0.0;

      for (int iDim = 0; iDim < nDim; iDim++) {
        su2double meanGrad = 0.5 * (gradI[iVar][iDim] + gradJ[iVar][iDim]);
        projNormal[iVar] += meanGrad * valNormal[iDim];
        if (correct) edgeProj += meanGrad * edgeVec[iDim];
      }

      projCorrected[iVar] = projNormal[iVar];
      if (correct) projCorrected[iVar] -= (edgeProj - (varJ[iVar]-varI[iVar])) * projVectorIj;
    }

    return projVectorIj;
  }

  /*!
   * \brief Set the value of the first blending function.
   * \param[in] f1I - Value of the first Menter blending function at point i.
   * \param[in] f1J - Value of the first Menter blending function at point j.
   */
  virtual void SetF1blending(su2double f1I, su2double f1J) {/* empty */};

  /*!
   * \brief Set the value of the second blending function.
   * \param[in] f2I - Value of the second Menter blending function at point i.
   */
  virtual void SetF2blending(su2double f2I) {/* empty */};

  /*!
   * \brief Set the value of the cross diffusion for the SST model.
   * \param[in] cDkwI - Value of the cross diffusion at point i.
   */
  virtual void SetCrossDiff(su2double cDkwI) {/* empty */};

  /*!
   * \brief Set the value of the effective intermittency for the LM model.
   * \param[in] intermittency_eff_i - Value of the effective intermittency at point i.
   */
  void SetIntermittencyEff(su2double valIntermittencyEffI) {
    intermittencyEffI = valIntermittencyEffI;
  }

  /*!
   * \brief Set the value of the intermittency for the LM model.
   * \param[in] intermittency_i - Value of the intermittency at point i.
   */
  void SetIntermittency(su2double valIntermittencyI) {
    intermittencyI = valIntermittencyI;
  }

  /*!
   * \brief Get the value of the effective intermittency for the transition model.
   * \param[in] intermittency_eff_i - Value of the effective intermittency at point i.
   */
  su2double GetIntermittencyEff() const { return intermittencyEffI; }

  /*!
   * \brief Set the gradient of the auxiliary variables.
   * \param[in] auxvarGradI - Gradient of the auxiliary variable at point i.
   * \param[in] auxvarGradJ - Gradient of the auxiliary variable at point j.
   */
  inline void SetAuxVarGrad(CMatrixView<const su2double> auxvarGradI,
                            CMatrixView<const su2double> auxvarGradJ) {
    auxVarGradI = auxvarGradI;
    auxVarGradJ = auxvarGradJ;
  }

  /*!
   * \brief Set the diffusion coefficient
   * \param[in] diffusioncoeffI - Value of the diffusion coefficients at i.
   * \param[in] diffusioncoeffJ - Value of the diffusion coefficients at j
   */
  inline void SetDiffusionCoeff(const su2double* diffusioncoeffI,
                                const su2double* diffusioncoeffJ) {
    diffusionCoeffI = diffusioncoeffI;
    diffusionCoeffJ = diffusioncoeffJ;
  }

  /*!
   * \brief Set the chemical source term of the species at the point.
   * \param[in] sourceTerm - Chemical source terms.
   */
  inline void SetChemicalSourceTerm(const su2double* sourceTerm) { chemicalSourceTermI = sourceTerm; }

  /*!
   * \brief Set the diagonal Jacobian of the chemical source term w.r.t. the density-weighted species variables.
   * \param[in] jacobian - Derivative of each source term w.r.t. its own species variable.
   */
  inline void SetChemicalSourceJacobian(const su2double* jacobian) { chemicalSourceJacobianI = jacobian; }

  /*!
   * \brief Set the heat flux due to enthalpy diffusion
   * \param[in] heatfluxdiffusion - Value of the heat flux due to enthalpy diffusion.
   */
  inline void SetHeatFluxDiffusion(su2double heatfluxdiffusion) { heatFluxDiffusion = heatfluxdiffusion; }

  /*!
   * \brief Set Jacobian of the heat flux due to enthalpy diffusion
   * \param[in] jacheatfluxdiffusion - Value of the heat flux jacobian due to enthalpy diffusion.
   */
  inline void SetJacHeatFluxDiffusion(su2double jacheatfluxdiffusion) {
    jacHeatFluxDiffusion = jacheatfluxdiffusion;
  }

  /*!
   * \brief Set the laminar viscosity.
   * \param[in] valLaminarViscosityI - Value of the laminar viscosity at point i.
   * \param[in] valLaminarViscosityJ - Value of the laminar viscosity at point j.
   */
  inline void SetLaminarViscosity(su2double valLaminarViscosityI,
                                  su2double valLaminarViscosityJ) {
    laminarViscosityI = valLaminarViscosityI;
    laminarViscosityJ = valLaminarViscosityJ;
  }

  /*!
   * \brief Set the thermal conductivity (translational/rotational)
   * \param[in] valThermalConductivityI - Value of the thermal conductivity at point i.
   * \param[in] valThermalConductivityJ - Value of the thermal conductivity at point j.
   * \param[in] iSpecies - Value of the species.
   */
  inline void SetThermalConductivity(su2double valThermalConductivityI,
                                     su2double valThermalConductivityJ) {
    thermalConductivityI = valThermalConductivityI;
    thermalConductivityJ = valThermalConductivityJ;
  }

    /*!
   * \brief Set the thermal conductivity (translational/rotational)
   * \param[in] val_thermal_conductivity_i - Value of the thermal conductivity at point i.
   * \param[in] val_thermal_conductivity_j - Value of the thermal conductivity at point j.
   * \param[in] iSpecies - Value of the species.
   */
  inline void SetThermalConductivityVe(su2double valThermalConductivityVeI,
                                     su2double valThermalConductivityVeJ) {
    thermalConductivityVeI = valThermalConductivityVeI;
    thermalConductivityVeJ = valThermalConductivityVeJ;
  }

  /*!
   * \brief Set the specifc heat c_p.
   * \param[in] specificHeatI - Value of the specific heat at point i.
   * \param[in] specificHeatJ - Value of the specific heat at point j.
   */
  inline void SetSpecificHeat(su2double specificHeatI,
                              su2double specificHeatJ) {
    cpI = specificHeatI;
    cpJ = specificHeatJ;
  }

  /*!
   * \brief Set the eddy viscosity.
   * \param[in] valEddyViscosityI - Value of the eddy viscosity at point i.
   * \param[in] valEddyViscosityJ - Value of the eddy viscosity at point j.
   */
  inline void SetEddyViscosity(su2double valEddyViscosityI,
                               su2double valEddyViscosityJ) {
    eddyViscosityI = valEddyViscosityI;
    eddyViscosityJ = valEddyViscosityJ;
  }

  /*!
   * \brief Set the turbulent kinetic energy.
   * \param[in] valTurbKeI - Value of the turbulent kinetic energy at point i.
   * \param[in] valTurbKeJ - Value of the turbulent kinetic energy at point j.
   */
  inline void SetTurbKineticEnergy(su2double valTurbKeI, su2double valTurbKeJ) {
    turbKeI = valTurbKeI;
    turbKeJ = valTurbKeJ;
  }

  /*!
   * \brief Set the stochastic variables from Langevin equations (Stochastic Backscatter Model).
   * \param[in] stochvarI - Value of the stochastic variable at point i.
   * \param[in] stochvarJ - Value of the stochastic variable at point j.
   * \param[in] iDim - Index of Langevin equation.
   */
  inline void SetStochVar(unsigned short iDim, su2double stochvarI, su2double stochvarJ) {
    stochVarI[iDim] = stochvarI;
    stochVarJ[iDim] = stochvarJ;
  }

  /*!
   * \brief Set the sensor to locate the box where the Stochastic Backscatter Model is active.
   * \param[in] valSbsInBoxI - 1 if point i lies inside the box where the model is active.
   */
  inline void SetSbsInBoxSensor(int8_t valSbsInBoxI) {
    sbsInBoxI = valSbsInBoxI;
  }

  /*!
   * \brief Set the LES sensor for hybrid RANS-LES methods.
   * \param[in] valLesModeI - Value of the LES sensor at point i.
   * \param[in] valLesModeJ - Value of the LES sensor at point j.
   */
  inline void SetLESMode(su2double valLesModeI, su2double valLesModeJ) {
    lesModeI = valLesModeI;
    lesModeJ = valLesModeJ;
  }

  /*!
   * \brief Set the value of the distance from the nearest wall.
   * \param[in] valDistI - Value of of the distance from point i to the nearest wall.
   * \param[in] valDistJ - Value of of the distance from point j to the nearest wall.
   */
  void SetDistance(su2double valDistI, su2double valDistJ) {
    distI = valDistI;
    distJ = valDistJ;
  }

  /*!
   * \brief Set the stochastic source term for the Langevin equations (Backscatter Model).
   * \param[in] valStochSource - Value of stochastic source term.
   * \param[in] iDim - Index of Langevin equation.
   */
  void SetStochSource(su2double valStochSource, unsigned short iDim) {
    stochSource[iDim] = valStochSource;
  }

  /*!
   * \brief Set the value of the roughness from the nearest wall.
   * \param[in] val_dist_i - Value of of the roughness of the nearest wall from point i
   * \param[in] val_dist_j - Value of of the roughness of the nearest wall from point j
   */
  void SetRoughness(su2double valRoughnessI, su2double valRoughnessJ) {
    roughnessI = valRoughnessI;
    roughnessJ = valRoughnessJ;
  }

  /*!
   * \brief Set coordinates of the points.
   * \param[in] valCoordI - Coordinates of the point i.
   * \param[in] valCoordJ - Coordinates of the point j.
   */
  inline void SetCoord(const su2double *valCoordI, const su2double *valCoordJ) {
    coordI = valCoordI;
    coordJ = valCoordJ;
  }

  /*!
   * \brief Set the velocity of the computational grid.
   * \param[in] gridvelI - Grid velocity of the point i.
   * \param[in] gridvelJ - Grid velocity of the point j.
   */
  inline void SetGridVel(const su2double *gridvelI, const su2double *gridvelJ) {
    gridVelI = gridvelI;
    gridVelJ = gridvelJ;
  }

  /*!
   * \brief Set the value of the pressure.
   * \param[in] valPressureI - Value of the pressure at point i.
   * \param[in] valPressureJ - Value of the pressure at point j.
   */
  void SetPressure(su2double valPressureI, su2double valPressureJ) {
    pressureI = valPressureI;
    pressureJ = valPressureJ;
  }

  /*!
   * \brief Set the value of the density for the incompressible solver.
   * \param[in] densityincI - Value of the pressure at point i.
   * \param[in] densityincJ - Value of the pressure at point j.
   */
  void SetDensity(su2double densityincI, su2double densityincJ) {
    densityIncI = densityincI;
    densityIncJ = densityincJ;
  }

  /*!
   * \brief Set the value of the beta for incompressible flows.
   * \param[in] betainc2I - Value of beta for incompressible flows at point i.
   * \param[in] betainc2J - Value of beta for incompressible flows at point j.
   */
  inline void SetBetaInc2(su2double betainc2I, su2double betainc2J) {
    betaInc2I = betainc2I;
    betaInc2J = betainc2J;
  }

  /*!
   * \brief Set the value of the sound speed.
   * \param[in] soundspeedI - Value of the sound speed at point i.
   * \param[in] soundspeedJ - Value of the sound speed at point j.
   */
  inline void SetSoundSpeed(su2double soundspeedI, su2double soundspeedJ) {
    soundSpeedI = soundspeedI;
    soundSpeedJ = soundspeedJ;
  }

  /*!
   * \brief Set the value of the enthalpy.
   * \param[in] valEnthalpyI - Value of the enthalpy at point i.
   * \param[in] valEnthalpyJ - Value of the enthalpy at point j.
   */
  inline void SetEnthalpy(su2double valEnthalpyI, su2double valEnthalpyJ) {
    enthalpyI = valEnthalpyI;
    enthalpyJ = valEnthalpyJ;
  }

  /*!
   * \brief Set the value of the spectral radius.
   * \param[in] valLambdaI - Value of the spectral radius at point i.
   * \param[in] valLambdaJ - Value of the spectral radius at point j.
   */
  inline void SetLambda(su2double valLambdaI, su2double valLambdaJ) {
    lambdaI = valLambdaI;
    lambdaJ = valLambdaJ;
  }

  /*!
   * \brief Set the value of undivided laplacian.
   * \param[in] valUndLaplI Undivided laplacian at point i.
   * \param[in] valUndLaplJ Undivided laplacian at point j.
   */
  inline void SetUndividedLaplacian(const su2double *valUndLaplI, const su2double *valUndLaplJ) {
    undLaplI = valUndLaplI;
    undLaplJ = valUndLaplJ;
  }

  /*!
   * \brief Set the value of the pressure sensor.
   * \param[in] valSensorI Pressure sensor at point i.
   * \param[in] valSensorJ Pressure sensor at point j.
   */
  inline void SetSensor(su2double valSensorI, su2double valSensorJ) {
    sensorI = valSensorI;
    sensorJ = valSensorJ;
  }

  /*!
   * \brief Set the number of neighbor to a point.
   * \param[in] valNeighborI - Number of neighbor to point i.
   * \param[in] valNeighborJ - Number of neighbor to point j.
   */
  inline void SetNeighbor(unsigned short valNeighborI, unsigned short valNeighborJ) {
    neighborI = valNeighborI;
    neighborJ = valNeighborJ;
  }

  /*!
   * \brief Set the value of the normal vector to the face between two points.
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   */
  inline void SetNormal(const su2double *valNormal) { normal = valNormal; }

  /*!
   * \brief Set the value of the volume of the control volume.
   * \param[in] valVolume Volume of the control volume.
   */
  inline void SetVolume(su2double valVolume) { volume = valVolume; }

  /*!
   * \brief Set the value of AvgVolume Variable.
   * \param[in] avgvolume AvgVolume Variable.
   */
  inline void SetAvgVolume(su2double avgvolume) { avgVolume = avgvolume; }

  /*!
  * \brief Sets the values of the roe dissipation.
  * \param[in] dissI - Dissipation value at node i
  * \param[in] dissJ - Dissipation value at node j
  */
  inline void SetDissipation(su2double dissI, su2double dissJ) {
    dissipationI = dissI;
    dissipationJ = dissJ;
  }

  /*!
  * \brief Get the final Roe dissipation factor.
  */
  inline su2double GetDissipation() const { return dissipationIj; }

  /*!
   * \brief Compute the projected inviscid flux vector.
   * \param[in] density - Pointer to the density.
   * \param[in] velocity - Pointer to the velocity.
   * \param[in] pressure - Pointer to the pressure.
   * \param[in] enthalpy - Pointer to the enthalpy.
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   * \param[out] projFlux - Pointer to the projected flux.
   */
  void GetInviscidProjFlux(const su2double *density, const su2double *velocity,
                           const su2double *pressure, const su2double *enthalpy,
                           const su2double *valNormal, su2double *projFlux) const;

  /*!
   * \brief Compute the projected inviscid flux vector for incompresible simulations
   * \param[in] density - Pointer to the density.
   * \param[in] velocity - Pointer to the velocity.
   * \param[in] pressure - Pointer to the pressure.
   * \param[in] betainc2 - Value of the artificial compresibility factor.
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   * \param[out] projFlux - Pointer to the projected flux.
   */
  void GetInviscidIncProjFlux(const su2double *density, const su2double *velocity,
                              const su2double *pressure, const su2double *betainc2,
                              const su2double *enthalpy, const su2double *valNormal,
                              su2double *projFlux) const;

  /*!
   * \brief Compute the projection of the inviscid Jacobian matrices.
   * \param[in] velocity Pointer to the velocity.
   * \param[in] energy Value of the energy.
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   * \param[in] scale - Scale of the projection.
   * \param[out] projJacTensor - Pointer to the projected inviscid Jacobian.
   */
  void GetInviscidProjJac(const su2double *velocity, const su2double *energy,
                          const su2double *valNormal, su2double scale,
                          su2double **projJacTensor) const;

  /*!
   * \brief Compute the projection of the inviscid Jacobian matrices (incompressible).
   * \param[in] density - Value of the density.
   * \param[in] velocity - Pointer to the velocity.
   * \param[in] betainc2 - Value of the artificial compresibility factor.
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   * \param[in] scale - Scale of the projection.
   * \param[out] projJacTensor - Pointer to the projected inviscid Jacobian.
   */
  void GetInviscidIncProjJac(const su2double *density, const su2double *velocity,
                             const su2double *betainc2, const su2double *valNormal,
                             su2double scale,
                             su2double **projJacTensor);

  /*!
   * \brief Compute the projection of the inviscid Jacobian matrices (overload for low speed preconditioner version).
   * \param[in] density - Value of the density.
   * \param[in] velocity - Pointer to the velocity.
   * \param[in] betainc2 - Value of the artificial compresibility factor.
   * \param[in] enthalpy - Value of the enthalpy.
   * \param[in] dRhodh - Value of the derivative of density w.r.t. enthalpy.
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   * \param[in] scale - Scale of the projection.
   * \param[out] projJacTensor - Pointer to the projected inviscid Jacobian.
   */
  void GetInviscidIncProjJac(const su2double *density,
                             const su2double *velocity,
                             const su2double *betainc2,
                             const su2double *enthalpy,
                             const su2double *dRhodh,
                             const su2double *valNormal,
                             su2double scale,
                             su2double **projJacTensor) const;

  /*!
   * \brief Compute the low speed preconditioning matrix.
   * \param[in] density - Value of the density.
   * \param[in] velocity - Pointer to the velocity.
   * \param[in] betainc2 - Value of the artificial compresibility factor.
   * \param[in] enthalpy - Value of the enthalpy.
   * \param[in] val_dRhodh - Value of the derivative of density w.r.t. enthalpy.
   * \param[out] precon - Pointer to the preconditioning matrix.
   */
  void GetPreconditioner(const su2double *density,
                         const su2double *velocity,
                         const su2double *betainc2,
                         const su2double *enthalpy,
                         const su2double *drhodh,
                         su2double **precon) const;

  /*!
   * \brief Compute the projection of the preconditioned inviscid Jacobian matrices.
   * \param[in] density - Value of the density.
   * \param[in] valLambda - Pointer to the velocity.
   * \param[in] betainc2 - Value of the artificial compresibility factor.
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   * \param[out] valProjJacTensor - Pointer to the projected inviscid Jacobian.
   */
  void GetPreconditionedProjJac(const su2double *density,
                                const su2double *valLambda,
                                const su2double *betainc2,
                                const su2double *valNormal,
                                su2double **valProjJacTensor) const;

  /*!
   * \brief Compute the projection of the inviscid Jacobian matrices for general fluid model.
   * \param[in] velocity Pointer to the velocity.
   * \param[in] val_energy Value of the energy.
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   * \param[in] scale - Scale of the projection.
   * \param[out] projJacTensor - Pointer to the projected inviscid Jacobian.
   */
  void GetInviscidProjJac(const su2double *velocity, const su2double *valEnthalphy,
                          const su2double *chi, const su2double *kappa,
                          const su2double *valNormal, su2double scale,
                          su2double **projJacTensor) const;

  /*!
   * \brief Mapping between primitives variables P and conservatives variables C.
   * \param[in] meanPrimVar - Mean value of the primitive variables.
   * \param[in] meanPrimVar - Mean Value of the secondary variables.
   * \param[out] jacPC - Pointer to the Jacobian dPdC.
   */
  void GetPrimitive2Conservative (const su2double *meanPrimVar,
                                  const su2double *meanSecVar,
                                  su2double **jacPC) const;

  /*!
   * \overload
   * \brief Computation of the matrix P for a generic fluid model
   * \param[in] density - Value of the density.
   * \param[in] velocity - Value of the velocity.
   * \param[in] soundspeed - Value of the sound speed.
   * \param[in] enthalpy - Value of the Enthalpy
   * \param[in] chi - Value of the derivative of Pressure with respect to the Density.
   * \param[in] kappa - Value of the derivative of Pressure with respect to the volume specific Static Energy.
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   * \param[out] pTensor - Pointer to the P matrix.
   */
  void GetPMatrix(const su2double *density, const su2double *velocity,
                  const su2double *soundspeed, const su2double *enthalpy,
                  const su2double *chi, const su2double *kappa,
                  const su2double *valNormal, su2double **pTensor) const;

  /*!
   * \brief Computation of the matrix P, this matrix diagonalize the conservative Jacobians in
   *        the form $P^{-1}(A.Normal)P=Lambda$.
   * \param[in] density - Value of the density.
   * \param[in] velocity - Velocity vector.
   * \param[in] soundspeed - Value of the sound speed.
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   * \param[out] pTensor - P matrix.
   */
  template <typename Matrix>
  void GetPMatrix(const su2double& density, const su2double* velocity,
                  const su2double& soundspeed, const su2double* valNormal,
                  Matrix& pTensor) const {
    const su2double rhooc = density / soundspeed;
    const su2double rhoxc = density * soundspeed;

    if (nDim == 2) {
      const su2double ke = 0.5 * GeometryToolbox::SquaredNorm(2, velocity);
      const su2double projvel = GeometryToolbox::DotProduct(2, velocity, valNormal);

      pTensor[0][0] = 1.0;
      pTensor[0][1] = 0.0;
      pTensor[0][2] = 0.5 * rhooc;
      pTensor[0][3] = 0.5 * rhooc;

      pTensor[1][0] = velocity[0];
      pTensor[1][1] = density * valNormal[1];
      pTensor[1][2] = 0.5 * (velocity[0] * rhooc + valNormal[0] * density);
      pTensor[1][3] = 0.5 * (velocity[0] * rhooc - valNormal[0] * density);

      pTensor[2][0] = velocity[1];
      pTensor[2][1] = -density * valNormal[0];
      pTensor[2][2] = 0.5 * (velocity[1] * rhooc + valNormal[1] * density);
      pTensor[2][3] = 0.5 * (velocity[1] * rhooc - valNormal[1] * density);

      pTensor[3][0] = ke;
      pTensor[3][1] = density * (velocity[0] * valNormal[1] - velocity[1] * valNormal[0]);
      pTensor[3][2] = 0.5 * (ke * rhooc + density * projvel + rhoxc / gammaMinusOne);
      pTensor[3][3] = 0.5 * (ke * rhooc - density * projvel + rhoxc / gammaMinusOne);
    } else {
      const su2double ke = 0.5 * GeometryToolbox::SquaredNorm(3, velocity);
      const su2double projvel = GeometryToolbox::DotProduct(3, velocity, valNormal);

      pTensor[0][0] = valNormal[0];
      pTensor[0][1] = valNormal[1];
      pTensor[0][2] = valNormal[2];
      pTensor[0][3] = 0.5 * rhooc;
      pTensor[0][4] = 0.5 * rhooc;

      pTensor[1][0] = velocity[0] * valNormal[0];
      pTensor[1][1] = velocity[0] * valNormal[1] - density * valNormal[2];
      pTensor[1][2] = velocity[0] * valNormal[2] + density * valNormal[1];
      pTensor[1][3] = 0.5 * (velocity[0] * rhooc + density * valNormal[0]);
      pTensor[1][4] = 0.5 * (velocity[0] * rhooc - density * valNormal[0]);

      pTensor[2][0] = velocity[1] * valNormal[0] + density * valNormal[2];
      pTensor[2][1] = velocity[1] * valNormal[1];
      pTensor[2][2] = velocity[1] * valNormal[2] - density * valNormal[0];
      pTensor[2][3] = 0.5 * (velocity[1] * rhooc + density * valNormal[1]);
      pTensor[2][4] = 0.5 * (velocity[1] * rhooc - density * valNormal[1]);

      pTensor[3][0] = velocity[2] * valNormal[0] - density * valNormal[1];
      pTensor[3][1] = velocity[2] * valNormal[1] + density * valNormal[0];
      pTensor[3][2] = velocity[2] * valNormal[2];
      pTensor[3][3] = 0.5 * (velocity[2] * rhooc + density * valNormal[2]);
      pTensor[3][4] = 0.5 * (velocity[2] * rhooc - density * valNormal[2]);

      pTensor[4][0] = ke * valNormal[0] + density * (velocity[1] * valNormal[2] - velocity[2] * valNormal[1]);
      pTensor[4][1] = ke * valNormal[1] + density * (velocity[2] * valNormal[0] - velocity[0] * valNormal[2]);
      pTensor[4][2] = ke * valNormal[2] + density * (velocity[0] * valNormal[1] - velocity[1] * valNormal[0]);
      pTensor[4][3] = 0.5 * (ke * rhooc + density * projvel + rhoxc / gammaMinusOne);
      pTensor[4][4] = 0.5 * (ke * rhooc - density * projvel + rhoxc / gammaMinusOne);
    }
  }

  /*!
   * \brief Computation of the matrix Rinv*Pe.
   * \param[in] beta2 - A variable in used to define Pe matrix.
   * \param[in] enthalpy - value of the enthalpy.
   * \param[in] soundspeed - value of the sound speed.
   * \param[in] density - value of the density.
   * \param[in] velocity - value of the velocity.
   * \param[out] valInvRInvPe - Pointer to the matrix of conversion from entropic to conserved variables.
   */
  void GetinvRinvPe(su2double beta2, su2double enthalpy, su2double soundspeed,
                    su2double density, const su2double* velocity,
                    su2double** valInvRInvPe) const;

  /*!
   * \brief Computation of the matrix R.
   * \param[in] pressure - value of the pressure.
   * \param[in] soundspeed - value of the sound speed.
   * \param[in] density - value of the density.
   * \param[in] velocity - value of the velocity.
   * \param[out] valInvRInvPe - Pointer to the matrix of conversion from entropic to conserved variables.
   */
  void GetRMatrix(su2double pressure, su2double soundspeed,
                  su2double density, const su2double* velocity,
                  su2double** valInvRInvPe) const;
  /*!
   * \brief Computation of the matrix R.
   * \param[in] soundspeed - value of the sound speed.
   * \param[in] density - value of the density.
   * \param[out] rMatrix - Pointer to the matrix of conversion from entropic to conserved variables.
   */
  void GetRMatrix(su2double soundspeed, su2double density, su2double **rMatrix) const;

  /*!
   * \brief Computation of the matrix R.
   * \param[in] soundspeed - value of the sound speed.
   * \param[in] density - value of the density.
   * \param[out] lMatrix - Pointer to the matrix of conversion from conserved to entropic variables.
   */
  void GetLMatrix(su2double soundspeed, su2double density, su2double **lMatrix) const;

  /*!
   * \brief Computation of the flow Residual Jacobian Matrix for Non Reflecting BC.
   * \param[in] val_soundspeed - value of the sound speed.
   * \param[in] density - value of the density.
   * \param[out] rC - Residual Jacoboan Matrix
   * \param[out] rCInv- inverse of the Residual Jacobian Matrix .
   */
  void ComputeResJacobianGiles(CFluidModel *fluidModel, su2double pressure, su2double density, const su2double *turboVel,
                               su2double alphaInBC, su2double gammaInBC,  su2double **rC, su2double **rCInv);

  /*!
   * \brief Computate the inverse of a 3x3 matrix
   * \param[in]  matrix     - the matrix to invert
   * \param[out] invMatrix  - inverse matrix.
   */
  void InvMatrix3D(su2double **matrix, su2double **invMatrix);

  /*!
   * \brief Computate the inverse of a 4x4 matrix
   * \param[in]  matrix    - the matrix to invert
   * \param[out] invMatrix - inverse matrix.
   */
  void InvMatrix4D(su2double **matrix, su2double **invMatrix);

  /*!
   * \brief Computation of the matrix R.
   * \param[in] soundspeed - value of the sound speed.
   * \param[in] density - value of the density.
   * \param[in] primJump - pointer to the vector containing the primitive variable jump (drho, dV, dp).
   * \param[out] charJump - pointer to the vector containing the characteristic variable jump.
   */
  void GetCharJump(su2double soundspeed, su2double density, const su2double *primJump, su2double *charJump) const;

  /*!
   * \brief Computation of the matrix Td, this matrix diagonalize the preconditioned conservative Jacobians
   *        in the form $Tg |Lambda| Td = Pc{-1}|Pc (A.Normal)|$.
   * \param[in] beta2 - A variable in used to define absPeJacobian matrix.
   * \param[in] rHat - A variable in used to define absPeJacobian matrix.
   * \param[in] sHat - A variable in used to define absPeJacobian matrix.
   * \param[in] tHat - A variable in used to define absPeJacobian matrix.
   * \param[in] rB2a2 - A variable in used to define absPeJacobian matrix.
   * \param[in] lambda - Eigenvalues of the Preconditioned Jacobian.
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   * \param[out] absPeJac - Pointer to the Preconditioned Jacobian matrix.
   */
  void GetPrecondJacobian(su2double beta2, su2double rHat, su2double sHat, su2double tHat,
                          su2double rB2a2, const su2double* lambda, const su2double* valNormal, su2double** absPeJac) const;

  /*!
   * \brief Computation of the matrix P^{-1}, this matrix diagonalize the conservative Jacobians
   * in the form $P^{-1}(A.Normal)P=Lambda$.
   * \param[in] density - Value of the density.
   * \param[in] velocity - Value of the velocity.
   * \param[in] soundspeed - Value of the sound speed.
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   * \param[out] invpTensor - Pointer to inverse of the P matrix.
   */
  void GetPMatrixInv(su2double **invpTensor, const su2double *density,
                      const su2double *velocity, const su2double *soundspeed,
                      const su2double *chi, const su2double *kappa,
                      const su2double *valNormal) const;

  /*!
   * \brief Computation of the matrix P^{-1}, this matrix diagonalize the conservative Jacobians
   *        in the form $P^{-1}(A.Normal)P=Lambda$.
   * \param[in] density - Value of the density.
   * \param[in] velocity - Velocity vector.
   * \param[in] soundspeed - Value of the sound speed.
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   * \param[out] invPTensor - Pointer to inverse of the P matrix.
   */
  template <typename Matrix>
  void GetPMatrixInv(const su2double& density, const su2double* velocity,
                      const su2double& soundspeed, const su2double* valNormal,
                      Matrix& invPTensor) const {
    const su2double rhoxc = density * soundspeed;
    const su2double c2 = pow(soundspeed, 2);
    const su2double gm1 = gammaMinusOne;
    const su2double k0orho = valNormal[0] / density;
    const su2double k1orho = valNormal[1] / density;
    const su2double gm1OC2 = gm1 / c2;
    const su2double gm1ORhoxc = gm1 / rhoxc;

    if (nDim == 3) {
      const su2double k2orho = valNormal[2] / density;
      const su2double ke = 0.5 * GeometryToolbox::SquaredNorm(3, velocity);
      const su2double projvelORho = GeometryToolbox::DotProduct(3, velocity, valNormal) / density;

      invPTensor[0][0] = valNormal[0] + k1orho * velocity[2] - k2orho * velocity[1] - valNormal[0] * gm1OC2 * ke;
      invPTensor[0][1] = valNormal[0] * gm1OC2 * velocity[0];
      invPTensor[0][2] = k2orho + valNormal[0] * gm1OC2 * velocity[1];
      invPTensor[0][3] = -k1orho + valNormal[0] * gm1OC2 * velocity[2];
      invPTensor[0][4] = -valNormal[0] * gm1OC2;

      invPTensor[1][0] = valNormal[1] + k2orho * velocity[0] - k0orho * velocity[2] - valNormal[1] * gm1OC2 * ke;
      invPTensor[1][1] = -k2orho + valNormal[1] * gm1OC2 * velocity[0];
      invPTensor[1][2] = valNormal[1] * gm1OC2 * velocity[1];
      invPTensor[1][3] = k0orho + valNormal[1] * gm1OC2 * velocity[2];
      invPTensor[1][4] = -valNormal[1] * gm1OC2;

      invPTensor[2][0] = valNormal[2] + k0orho * velocity[1] - k1orho * velocity[0] - valNormal[2] * gm1OC2 * ke;
      invPTensor[2][1] = k1orho + valNormal[2] * gm1OC2 * velocity[0];
      invPTensor[2][2] = -k0orho + valNormal[2] * gm1OC2 * velocity[1];
      invPTensor[2][3] = valNormal[2] * gm1OC2 * velocity[2];
      invPTensor[2][4] = -valNormal[2] * gm1OC2;

      invPTensor[3][0] = -projvelORho + gm1ORhoxc * ke;
      invPTensor[3][1] = k0orho - gm1ORhoxc * velocity[0];
      invPTensor[3][2] = k1orho - gm1ORhoxc * velocity[1];
      invPTensor[3][3] = k2orho - gm1ORhoxc * velocity[2];
      invPTensor[3][4] = gm1ORhoxc;

      invPTensor[4][0] = projvelORho + gm1ORhoxc * ke;
      invPTensor[4][1] = -k0orho - gm1ORhoxc * velocity[0];
      invPTensor[4][2] = -k1orho - gm1ORhoxc * velocity[1];
      invPTensor[4][3] = -k2orho - gm1ORhoxc * velocity[2];
      invPTensor[4][4] = gm1ORhoxc;
    } else {
      const su2double ke = 0.5 * GeometryToolbox::SquaredNorm(2, velocity);
      const su2double projvelORho = GeometryToolbox::DotProduct(2, velocity, valNormal) / density;

      invPTensor[0][0] = 1 - gm1OC2 * ke;
      invPTensor[0][1] = gm1OC2 * velocity[0];
      invPTensor[0][2] = gm1OC2 * velocity[1];
      invPTensor[0][3] = -gm1OC2;

      invPTensor[1][0] = -k1orho * velocity[0] + k0orho * velocity[1];
      invPTensor[1][1] = k1orho;
      invPTensor[1][2] = -k0orho;
      invPTensor[1][3] = 0;

      invPTensor[2][0] = -projvelORho + gm1ORhoxc * ke;
      invPTensor[2][1] = k0orho - gm1ORhoxc * velocity[0];
      invPTensor[2][2] = k1orho - gm1ORhoxc * velocity[1];
      invPTensor[2][3] = gm1ORhoxc;

      invPTensor[3][0] = projvelORho + gm1ORhoxc * ke;
      invPTensor[3][1] = -k0orho - gm1ORhoxc * velocity[0];
      invPTensor[3][2] = -k1orho - gm1ORhoxc * velocity[1];
      invPTensor[3][3] = gm1ORhoxc;
    }
  }

  /*!
   * \brief Compute viscous residual and jacobian.
   */
  void GetAdjViscousFluxJac(su2double pressureI, su2double pressureJ, su2double densityI, su2double densityJ,
                             su2double viscDensI, su2double viscDensJ, const su2double *velocityI, const su2double *velocityJ,
                             su2double sqVelI, su2double sqVelJ,
                             su2double xiDensI, su2double xiDensJ, su2double **meanGradPhi, const su2double *meanGradPsiE,
                             su2double dPhiEDn, const su2double *normal, const su2double *edgeVector, su2double distIj2,
                             su2double *residualI, su2double *residualJ,
                             su2double **jacobianIi, su2double **jacobianIj,
                             su2double **jacobianJi, su2double **jacobianJj, bool implicit) const;

  /*!
   * \brief Computation of the projected inviscid lambda (eingenvalues).
   * \param[in] velocity - Value of the velocity.
   * \param[in] soundspeed - Value of the sound speed.
   * \param[in] valNormal - Normal vector, the norm of the vector is the area of the face.
   * \param[in] lambdaVector - Pointer to Lambda matrix.
   */
  void GetJacInviscidLambdaFabs(const su2double *velocity, su2double soundspeed,
                                 const su2double *valNormal, su2double *lambdaVector) const;

  /*!
   * \brief Compute the numerical residual.
   * \param[out] residual - Pointer to the total residual.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void ComputeResidual(su2double *residual, CConfig* config) { }

  /*!
   * \overload
   * \param[out] residual - Pointer to the total residual.
   * \param[out] jacobianI - Jacobian of the numerical method at node i (implicit computation).
   * \param[out] jacobianJ - Jacobian of the numerical method at node j (implicit computation).
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void ComputeResidual(su2double *residual, su2double **jacobianI,
                                      su2double **jacobianJ, CConfig* config) { }

  /*!
   * \overload For numerics classes that store the residual/flux and Jacobians internally.
   * \param[in] config - Definition of the particular problem.
   * \return A lightweight const-view (read-only) of the residual/flux and Jacobians.
   */
  inline virtual ResidualType<> ComputeResidual(const CConfig* config) { return ResidualType<>(nullptr,nullptr,nullptr); }

  /*!
   * \overload
   * \param[out] residualI - Pointer to the total residual at point i.
   * \param[out] residualJ - Pointer to the total viscosity residual at point j.
   * \param[out] jacobianIi - Jacobian of the numerical method at node i (implicit computation) from node i.
   * \param[out] jacobianIj - Jacobian of the numerical method at node i (implicit computation) from node j.
   * \param[out] jacobianJi - Jacobian of the numerical method at node j (implicit computation) from node i.
   * \param[out] jacobianJj - Jacobian of the numerical method at node j (implicit computation) from node j.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void ComputeResidual(su2double *residualI,
                                      su2double *residualJ,
                                      su2double **jacobianIi,
                                      su2double **jacobianIj,
                                      su2double **jacobianJi,
                                      su2double **jacobianJj, CConfig* config) { }

  /*!
   * \overload
   * \param[out] resconvI - Pointer to the convective residual at point i.
   * \param[out] resviscI - Pointer to the artificial viscosity residual at point i.
   * \param[out] resconvJ - Pointer to the convective residual at point j.
   * \param[out] resviscJ - Pointer to the artificial viscosity residual at point j.
   * \param[out] jacobianIi - Jacobian of the numerical method at node i (implicit computation) from node i.
   * \param[out] jacobianIj - Jacobian of the numerical method at node i (implicit computation) from node j.
   * \param[out] jacobianJi - Jacobian of the numerical method at node j (implicit computation) from node i.
   * \param[out] jacobianJj - Jacobian of the numerical method at node j (implicit computation) from node j.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void ComputeResidual(su2double *resconvI, su2double *resviscI,
                                      su2double *resconvJ, su2double *resviscJ,
                                      su2double **jacobianIi,
                                      su2double **jacobianIj,
                                      su2double **jacobianJi,
                                      su2double **jacobianJj, CConfig* config) { }

  /*!
   * \overload
   * \param[out] resconv - Pointer to the convective residual.
   * \param[out] resvisc - Pointer to the artificial viscosity residual.
   * \param[out] jacobianI - Jacobian of the numerical method at node i (implicit computation).
   * \param[out] jacobianJ - Jacobian of the numerical method at node j (implicit computation).
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual void ComputeResidual(su2double *resconv, su2double *resvisc,
                               su2double **jacobianI, su2double **jacobianJ,
                               CConfig *config) {}

  /*!
   * \overload
   * \param[in] config - Definition of the particular problem.
   * \param[out] residual - residual of the source terms
   * \param[out] jacobianI - Jacobian of the source terms
   */
  inline virtual void ComputeResidual(su2double *residual, su2double **jacobianI, CConfig* config) { }

  /*!
   * \brief Residual for transition problems.
   * \param[out] residual - Pointer to the total residual.
   * \param[out] jacobianI - Jacobian of the numerical method at node i (implicit computation).
   * \param[out] jacobianJ - Jacobian of the numerical method at node j (implicit computation).
   * \param[in] config - Definition of the particular problem.
   * \param[out] gammaSep
   */
  inline virtual void ComputeResidualTransLM(su2double *residual,
                                              su2double **jacobianI,
                                              su2double **jacobianJ, CConfig* config,
                                              su2double &gammaSep) { }

  /*!
   * \brief Residual for source term integration.
   * \param[out] val_residual - Pointer to the source residual containing chemistry terms.
   * \param[in] config - Definition of the particular problem.
   */
  inline virtual ResidualType<> ComputeAxisymmetric(const CConfig* config) { return ResidualType<>(nullptr,nullptr,nullptr); }

  /*!
   * \overload For numerics classes that store the residual/flux and Jacobians internally.
   * \param[in] config - Definition of the particular problem.
   * \return A lightweight const-view (read-only) of the residual/flux and Jacobians.
   */
  inline virtual ResidualType<> ComputeVibRelaxation(const CConfig* config) { return ResidualType<>(nullptr,nullptr,nullptr); }

  /*!
   * \brief Calculation of the chemistry source term
   * \param[in] config - Definition of the particular problem.
   * \param[out] val_residual - residual of the source terms
   * \param[out] val_Jacobian_i - Jacobian of the source terms
   */
  inline virtual ResidualType<> ComputeChemistry(const CConfig* config) { return ResidualType<>(nullptr,nullptr,nullptr); }

  /*!
   * \brief Check if residual constains a NaN value
   * \param[in] config - Definition of the particular problem.
   * \param[in] residual - residual of the numeric function.
   * \param[out] ERR - Presencse of NaN in vector
   */
  static bool CheckResidualNaNs(bool implicit, int nVar, const ResidualType<> residual) {

    bool err = false;
    const bool jacJ = residual.jacobianJ != nullptr;

    for (auto iVar = 0; iVar<nVar; iVar++){
      if (std::isnan(SU2_TYPE::GetValue(residual[iVar]))) err = true;

      if (implicit) {
        for (auto jVar = 0; jVar < nVar; jVar++){
          if (std::isnan(SU2_TYPE::GetValue(residual.jacobianI[iVar][jVar]))) err = true;
          if ((jacJ) && (std::isnan(SU2_TYPE::GetValue(residual.jacobianJ[iVar][jVar])))) err = true;
        }
      }
    }
    return err;
  }

  /*!
   * \brief A virtual member.
   */
  inline virtual su2double GetGammaBC(void) const { return 0.0; }

  /*!
   * \brief A virtual member to compute the tangent matrix in structural problems
   * \param[in] elementContainer - Element structure for the particular element integrated.
   */
  inline virtual void ComputeTangentMatrix(CElement *elementContainer, const CConfig* config) { }

  /*!
   * \brief A virtual member to compute the nodal stress term in non-linear structural problems
   * \param[in] elementContainer - Definition of the particular element integrated.
   */
  inline virtual void ComputeNodalStressTerm(CElement *elementContainer, const CConfig* config) { }

  /*!
   * \brief Set the element-based local Young's modulus in mesh problems
   * \param[in] iElem - Element index.
   * \param[in] e - Value of elasticity modulus.
   */
  inline virtual void SetMeshElasticProperties(unsigned long iElem, su2double e) { }

  /*!
   * \brief A virtual member to set the value of the design variables
   * \param[in] iDV - Index of the design variable.
   * \param[in] dv - Value of the design variable
   */
  inline virtual void SetDVVal(unsigned short iDV, su2double dv) { }

  /*!
   * \brief A virtual member to retrieve the value of the design variables
   * \param[in] iDV - Index of the design variable.
   */
  inline virtual su2double GetDVVal(unsigned short iDV) const { return 0.0; }

  /*!
   * \brief A virtual member to set the electric field
   * \param[in] EField_DV - New electric field computed by adjoint methods.
   */
  inline virtual void SetElectricField(unsigned short iDV, su2double eField) { }

  /*!
   * \brief A virtual member to set the material properties
   * \param[in] iVal - Index of the region of concern
   * \param[in] e - Value of the Young Modulus.
   * \param[in] nu - Value of the Poisson's ratio.
   */
  inline virtual void SetMaterialProperties(unsigned short iVal, su2double e, su2double nu) { }

  /*!
   * \brief A virtual member to set the material properties
   * \param[in] iVal - Index of the region of concern
   * \param[in] rho - Value of the density (inertial effects).
   * \param[in] rhoDL - Value of the density (dead load effects).
   */
  inline virtual void SetMaterialDensity(unsigned short iVal, su2double rho, su2double rhoDL) { }

  /*!
   * \brief A virtual member to compute the mass matrix
   * \param[in] elementContainer - Element structure for the particular element integrated.
   */
  inline virtual void ComputeMassMatrix(CElement *elementContainer, const CConfig* config) { }

  /*!
   * \brief A virtual member to compute the residual component due to body forces.
   * \param[in] elementContainer - Element structure for the particular element integrated.
   */
  inline virtual void ComputeBodyForces(CElement *elementContainer, const CConfig* config) { }

  /*!
   * \brief A virtual member to compute the averaged nodal stresses
   * \param[in] elementContainer - Element structure for the particular element integrated.
   */
  inline virtual su2double ComputeAveragedNodalStress(CElement *elementContainer, const CConfig* config) { return 0; }

  /*!
   * \brief Computes a basis of orthogonal vectors from a supplied vector
   * \param[in] config - Normal vector
   */
  void CreateBasis(const su2double *valNormal, su2double* l, su2double* m);

  /*!
   * \brief Set the value of the Tauwall
   * \param[in] tauwallI - Tauwall at point i
   * \param[in] tauwallJ - Tauwall at point j
   */
  inline virtual void SetTauWall(su2double tauwallI, su2double tauwallJ) { }

  /*!
   * \brief - Calculate the central/upwind blending function for a face
   *
   * At its simplest level, this function will calculate the average
   * value of the "Roe dissipation" or central/upwind blending function
   * at a face. If Ducros shock sensors are used, then this method will
   * also adjust the central/upwind blending to account for shocks.
   *
   * \param[in] dissipationI - Value of the blending function at point i
   * \param[in] dissipationJ - Value of the bledning function at point j
   * \param[in] sensorI - Shock sensor at point i
   * \param[in] sensorJ - Shock sensor at point j
   * \param[in] config - The configuration of the problem
   * \return Dissipation_ij - Blending parameter at face
   */
  su2double GetRoeDissipation(const su2double dissipationI, const su2double dissipationJ,
                               const su2double sensorI, const su2double sensorJ, const CConfig* config) const;

  /*!
   * \brief Set the value of the radiation variable.
   * \param[in] radvarI - Value of the turbulent variable at point i.
   * \param[in] radvarJ - Value of the turbulent variable at point j.
   */
  inline virtual void SetRadVar(const su2double *radvarI, const su2double *radvarJ) { }

  /*!
   * \brief Set the gradient of the radiation variables.
   * \param[in] radvarGradI - Gradient of the turbulent variable at point i.
   * \param[in] radvarGradJ - Gradient of the turbulent variable at point j.
   */
  inline virtual void SetRadVarGradient(CMatrixView<const su2double> radvarGradI,
                                        CMatrixView<const su2double> radvarGradJ) { }

  /*!
   * \brief Set the gradient of the radiation variables.
   * \param[in] radvarSource - Source term (and jacobian term) of the radiative heat transfer.
   */
  inline void SetRadVarSource(const su2double *radvarSource) { radVarSource = radvarSource; }

  /*!
   * \brief Set the pressure derivatives.
   * \param[in] dPdUI - pressure derivatives at i.
   * \param[in] dPdUJ - pressure derivatives at j.
   */
  virtual inline void SetdPdU(su2double *dPdUI, su2double *dPdUJ)       { }

  /*!
   * \brief Set the temperature derivatives.
   * \param[in] dTdUI - temperature derivatives at i.
   * \param[in] dTdUJ - temperature derivatives at j.
   */
  virtual inline void SetdTdU(su2double *dTdUI, su2double *dTdUJ)       { }

  /*!
   * \brief Set the vib-el temperture derivatives.
   * \param[in] dTvedUI - t_ve derivatives at i.
   * \param[in] dTvedUJ - t_ve derivatives at j.
   */
  virtual inline void SetdTvedU(su2double *dTvedUI, su2double *dTvedUJ) { }

  /*!
   * \brief Set the vib-elec energy.
   * \param[in] eveI - vib-el energy at i.
   * \param[in] eveJ - vib-el energy at j.
   */
  virtual inline void SetEve(su2double *eveI, su2double *eveJ)          { }

  /*!
   * \brief Set the vib-elec specific heat.
   * \param[in] cvveI - Cvve at i.
   * \param[in] cvveJ - Cvve at j.
   */
  virtual inline void SetCvve(su2double *cvveI, su2double *cvveJ)       { }

  /*!
   * \brief Set the ratio of specific heats.
   * \param[in] gammaI - Gamma at i.
   * \param[in] gammaJ - Gamma at j.
   */
  virtual inline void SetGamma(su2double gammaI, su2double gammaJ)       { }

  /*!
   * \brief Set massflow, heatflow & inlet temperature for streamwise periodic flow.
   * \param[in] solverSPvals - Struct holding the values.
   */
  virtual void SetStreamwisePeriodicValues(const StreamwisePeriodicValues solverSPvals) { }

  /*!
   * \brief SetMassFlux
   * \param[in] valMassFlux: Mass flux across the edge
   */
  inline void SetMassFlux(const su2double valMassFlux) { massFlux = valMassFlux; }

  /*!
   * \brief Obtain information on bounded scalar problem
   * \return is_bounded_scalar : scalar solver uses bounded scalar convective transport
   */
  inline bool GetBoundedScalar() const { return boundedScalar;}
};

/*!
 * /brief Alias for a "do nothing" source term class
 */
using CSourceNothing = CNumerics;
