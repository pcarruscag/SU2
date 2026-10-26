/*!
 * \file sgs_model.inl
 * \brief In-Line subroutines of the <i>sgs_model.hpp</i> file.
 * \author E. van der Weide, T. Economon, P. Urbanczyk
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

inline CSGSModel::CSGSModel(void){}
inline CSGSModel::~CSGSModel(void){}

inline su2double CSGSModel::ComputeEddyViscosity2D(const su2double rho,
                                                    const su2double dudx,
                                                    const su2double dudy,
                                                    const su2double dvdx,
                                                    const su2double dvdy,
                                                    const su2double lenScale,
                                                    const su2double distToWall) {
  return 0.0;
}

inline su2double CSGSModel::ComputeEddyViscosity3D(const su2double rho,
                                                    const su2double dudx,
                                                    const su2double dudy,
                                                    const su2double dudz,
                                                    const su2double dvdx,
                                                    const su2double dvdy,
                                                    const su2double dvdz,
                                                    const su2double dwdx,
                                                    const su2double dwdy,
                                                    const su2double dwdz,
                                                    const su2double lenScale,
                                                    const su2double distToWall) {
  return 0.0;
}

inline void CSGSModel::ComputeGradEddyViscosity2D(const su2double rho,
                                                   const su2double drhodx,
                                                   const su2double drhody,
                                                   const su2double dudx,
                                                   const su2double dudy,
                                                   const su2double dvdx,
                                                   const su2double dvdy,
                                                   const su2double d2udx2,
                                                   const su2double d2udy2,
                                                   const su2double d2udxdy,
                                                   const su2double d2vdx2,
                                                   const su2double d2vdy2,
                                                   const su2double d2vdxdy,
                                                   const su2double lenScale,
                                                   const su2double distToWall,
                                                         su2double &dMuTdx,
                                                         su2double &dMuTdy) {
  dMuTdx = dMuTdy = 0.0;
}

inline void CSGSModel::ComputeGradEddyViscosity3D(const su2double rho,
                                                   const su2double drhodx,
                                                   const su2double drhody,
                                                   const su2double drhodz,
                                                   const su2double dudx,
                                                   const su2double dudy,
                                                   const su2double dudz,
                                                   const su2double dvdx,
                                                   const su2double dvdy,
                                                   const su2double dvdz,
                                                   const su2double dwdx,
                                                   const su2double dwdy,
                                                   const su2double dwdz,
                                                   const su2double d2udx2,
                                                   const su2double d2udy2,
                                                   const su2double d2udz2,
                                                   const su2double d2udxdy,
                                                   const su2double d2udxdz,
                                                   const su2double d2udydz,
                                                   const su2double d2vdx2,
                                                   const su2double d2vdy2,
                                                   const su2double d2vdz2,
                                                   const su2double d2vdxdy,
                                                   const su2double d2vdxdz,
                                                   const su2double d2vdydz,
                                                   const su2double d2wdx2,
                                                   const su2double d2wdy2,
                                                   const su2double d2wdz2,
                                                   const su2double d2wdxdy,
                                                   const su2double d2wdxdz,
                                                   const su2double d2wdydz,
                                                   const su2double lenScale,
                                                   const su2double distToWall,
                                                         su2double &dMuTdx,
                                                         su2double &dMuTdy,
                                                         su2double &dMuTdz) {
  dMuTdx = dMuTdy = dMuTdz = 0.0;
}

inline CSmagorinskyModel::CSmagorinskyModel(void) : CSGSModel() {
  constSmag  = 0.1;
  filterMult = 2.0;
}

inline CSmagorinskyModel::~CSmagorinskyModel(void){}

inline su2double CSmagorinskyModel::ComputeEddyViscosity2D(const su2double rho,
                                                            const su2double dudx,
                                                            const su2double dudy,
                                                            const su2double dvdx,
                                                            const su2double dvdy,
                                                            const su2double lenScale,
                                                            const su2double distToWall) {
  /* Constant coefficient Smagorinsky SGS is calculated:
   * ( C_s * L_c )^2 * |S(x,t)|
   * C_s = Smagorinsky constant
   * L_c = Filter width
   * S(x,t) = Rate of Strain Tensor ( 1/2 [ du_i/dx_j + du_j/dx_i] )
   */
  const su2double cSFilterWidth = constSmag*filterMult*lenScale;

  const su2double s12          = 0.5*(dudy + dvdx);
  const su2double strainRate2 = 2.0*(dudx*dudx + dvdy*dvdy + 2.0*s12*s12);

  /* Return the SGS dynamic viscosity. */
  return rho*cSFilterWidth*cSFilterWidth*sqrt(strainRate2);
}

inline su2double CSmagorinskyModel::ComputeEddyViscosity3D(const su2double rho,
                                                            const su2double dudx,
                                                            const su2double dudy,
                                                            const su2double dudz,
                                                            const su2double dvdx,
                                                            const su2double dvdy,
                                                            const su2double dvdz,
                                                            const su2double dwdx,
                                                            const su2double dwdy,
                                                            const su2double dwdz,
                                                            const su2double lenScale,
                                                            const su2double distToWall) {
  /* Constant coefficient Smagorinsky SGS is calculated:
   * ( C_s * L_c )^2 * |S(x,t)|
   * C_s = Smagorinsky constant
   * L_c = Filter width
   * S(x,t) = Rate of Strain Tensor ( 1/2 [ du_i/dx_j + du_j/dx_i] )
   */
  const su2double cSFilterWidth = constSmag*filterMult*lenScale;

  const su2double s12 = 0.5*(dudy + dvdx);
  const su2double s13 = 0.5*(dudz + dwdx);
  const su2double s23 = 0.5*(dvdz + dwdy);

  const su2double strainRate2 = 2.0*(dudx*dudx + dvdy*dvdy + dwdz*dwdz
                               +      2.0*(s12*s12 + s13*s13 + s23*s23));

  /* Return the SGS dynamic viscosity. */
  return rho*cSFilterWidth*cSFilterWidth*sqrt(strainRate2);
}

inline void CSmagorinskyModel::ComputeGradEddyViscosity2D(const su2double rho,
                                                           const su2double drhodx,
                                                           const su2double drhody,
                                                           const su2double dudx,
                                                           const su2double dudy,
                                                           const su2double dvdx,
                                                           const su2double dvdy,
                                                           const su2double d2udx2,
                                                           const su2double d2udy2,
                                                           const su2double d2udxdy,
                                                           const su2double d2vdx2,
                                                           const su2double d2vdy2,
                                                           const su2double d2vdxdy,
                                                           const su2double lenScale,
                                                           const su2double distToWall,
                                                                 su2double &dMuTdx,
                                                                 su2double &dMuTdy) {
  SU2_MPI::Error("Not implemented yet", CURRENT_FUNCTION);
}

inline void CSmagorinskyModel::ComputeGradEddyViscosity3D(const su2double rho,
                                                           const su2double drhodx,
                                                           const su2double drhody,
                                                           const su2double drhodz,
                                                           const su2double dudx,
                                                           const su2double dudy,
                                                           const su2double dudz,
                                                           const su2double dvdx,
                                                           const su2double dvdy,
                                                           const su2double dvdz,
                                                           const su2double dwdx,
                                                           const su2double dwdy,
                                                           const su2double dwdz,
                                                           const su2double d2udx2,
                                                           const su2double d2udy2,
                                                           const su2double d2udz2,
                                                           const su2double d2udxdy,
                                                           const su2double d2udxdz,
                                                           const su2double d2udydz,
                                                           const su2double d2vdx2,
                                                           const su2double d2vdy2,
                                                           const su2double d2vdz2,
                                                           const su2double d2vdxdy,
                                                           const su2double d2vdxdz,
                                                           const su2double d2vdydz,
                                                           const su2double d2wdx2,
                                                           const su2double d2wdy2,
                                                           const su2double d2wdz2,
                                                           const su2double d2wdxdy,
                                                           const su2double d2wdxdz,
                                                           const su2double d2wdydz,
                                                           const su2double lenScale,
                                                           const su2double distToWall,
                                                                 su2double &dMuTdx,
                                                                 su2double &dMuTdy,
                                                                 su2double &dMuTdz) {
  SU2_MPI::Error("Not implemented yet", CURRENT_FUNCTION);
}

inline CWALEModel::CWALEModel(void) : CSGSModel() {
  constWALE = 0.325;
}

inline CWALEModel::~CWALEModel(void){}

inline su2double CWALEModel::ComputeEddyViscosity2D(const su2double rho,
                                                     const su2double dudx,
                                                     const su2double dudy,
                                                     const su2double dvdx,
                                                     const su2double dvdy,
                                                     const su2double lenScale,
                                                     const su2double distToWall) {
  /* Compute the length scale in WALE. */
  const su2double lenScaleWale = constWALE*lenScale;

  /* Compute the strain rate tensor, which is symmetric. */
  const su2double s11 = dudx, s22 = dvdy;
  const su2double s12 = 0.5*(dudy + dvdx);

  /* Compute the values of the Sd tensor. First without the trace
     correction of the diagonal terms. */
  su2double sd11 = dudx*dudx + dudy*dvdx;
  su2double sd22 = dvdx*dudy + dvdy*dvdy;

  const su2double sd12 = 0.5*(dudx*dudy + dudy*dvdy + dvdx*dudx + dvdy*dvdx);

  /* Correct the diagonal elements, such that the trace of the Sd tensor is zero
     Note that this comes from the 3D formulation. */
  const su2double thirdTrace = (sd11 + sd22)/3.0;

  sd11 -= thirdTrace;
  sd22 -= thirdTrace;

  /* Compute the summation of both tensors. */
  const su2double sumS  = s11 *s11  + s22 *s22  + 2.0*s12 *s12;
  const su2double sumSd = sd11*sd11 + sd22*sd22 + 2.0*sd12*sd12;

  /* Compute the kinematic eddy viscosity. */
  const su2double sumSdPow32 = sumSd*sqrt(sumSd);
  const su2double sumSdPow54 = sqrt(sumSdPow32*sumSd);
  const su2double sumSPow52  = sumS*sumS*sqrt(sumS);
  const su2double denom       = sumSPow52 + sumSdPow54;

  const su2double nuEddy = lenScaleWale*lenScaleWale*sumSdPow32
                         / max(denom, 1.e-20);

  /* Return the SGS dynamic viscosity. */
  return rho*nuEddy;
}

inline su2double CWALEModel::ComputeEddyViscosity3D(const su2double rho,
                                                     const su2double dudx,
                                                     const su2double dudy,
                                                     const su2double dudz,
                                                     const su2double dvdx,
                                                     const su2double dvdy,
                                                     const su2double dvdz,
                                                     const su2double dwdx,
                                                     const su2double dwdy,
                                                     const su2double dwdz,
                                                     const su2double lenScale,
                                                     const su2double distToWall) {
  /* Compute the length scale in WALE. */
  const su2double lenScaleWale = constWALE*lenScale;

  /* Compute the strain rate tensor, which is symmetric. */
  const su2double s11 = dudx, s22 = dvdy, s33 = dwdz;
  const su2double s12 = 0.5*(dudy + dvdx);
  const su2double s13 = 0.5*(dudz + dwdx);
  const su2double s23 = 0.5*(dvdz + dwdy);

  /* Compute the values of the Sd tensor. First without the trace
     correction of the diagonal terms. */
  su2double sd11 = dudx*dudx + dudy*dvdx + dudz*dwdx;
  su2double sd22 = dvdx*dudy + dvdy*dvdy + dvdz*dwdy;
  su2double sd33 = dwdx*dudz + dwdy*dvdz + dwdz*dwdz;

  const su2double sd12 = 0.5*(dudx*dudy + dudy*dvdy + dudz*dwdy
                       +      dvdx*dudx + dvdy*dvdx + dvdz*dwdx);
  const su2double sd13 = 0.5*(dudx*dudz + dudy*dvdz + dudz*dwdz
                       +      dwdx*dudx + dwdy*dvdx + dwdz*dwdx);
  const su2double sd23 = 0.5*(dvdx*dudz + dvdy*dvdz + dvdz*dwdz
                       +      dwdx*dudy + dwdy*dvdy + dwdz*dwdy);

  /* Correct the diagonal elements, such that the trace of the Sd tensor is zero. */
  const su2double thirdTrace = (sd11 + sd22 + sd33)/3.0;

  sd11 -= thirdTrace;
  sd22 -= thirdTrace;
  sd33 -= thirdTrace;

  /* Compute the summation of both tensors. */
  const su2double sumS  = s11*s11 + s22*s22 + s33*s33
                        + 2.0*(s12*s12 + s13*s13 + s23*s23);
  const su2double sumSd = sd11*sd11 + sd22*sd22 + sd33*sd33
                        + 2.0*(sd12*sd12 + sd13*sd13 + sd23*sd23);

  /* Compute the kinematic eddy viscosity. */
  const su2double sumSdPow32 = sumSd*sqrt(sumSd);
  const su2double sumSdPow54 = sqrt(sumSdPow32*sumSd);
  const su2double sumSPow52  = sumS*sumS*sqrt(sumS);
  const su2double denom       = sumSPow52 + sumSdPow54;

  const su2double nuEddy = lenScaleWale*lenScaleWale*sumSdPow32
                         / max(denom, 1.e-20);

  /* Return the SGS dynamic viscosity. */
  return rho*nuEddy;
}

inline void CWALEModel::ComputeGradEddyViscosity2D(const su2double rho,
                                                    const su2double drhodx,
                                                    const su2double drhody,
                                                    const su2double dudx,
                                                    const su2double dudy,
                                                    const su2double dvdx,
                                                    const su2double dvdy,
                                                    const su2double d2udx2,
                                                    const su2double d2udy2,
                                                    const su2double d2udxdy,
                                                    const su2double d2vdx2,
                                                    const su2double d2vdy2,
                                                    const su2double d2vdxdy,
                                                    const su2double lenScale,
                                                    const su2double distToWall,
                                                          su2double &dMuTdx,
                                                          su2double &dMuTdy) {
  SU2_MPI::Error("Not implemented yet", CURRENT_FUNCTION);
}

inline void CWALEModel::ComputeGradEddyViscosity3D(const su2double rho,
                                                    const su2double drhodx,
                                                    const su2double drhody,
                                                    const su2double drhodz,
                                                    const su2double dudx,
                                                    const su2double dudy,
                                                    const su2double dudz,
                                                    const su2double dvdx,
                                                    const su2double dvdy,
                                                    const su2double dvdz,
                                                    const su2double dwdx,
                                                    const su2double dwdy,
                                                    const su2double dwdz,
                                                    const su2double d2udx2,
                                                    const su2double d2udy2,
                                                    const su2double d2udz2,
                                                    const su2double d2udxdy,
                                                    const su2double d2udxdz,
                                                    const su2double d2udydz,
                                                    const su2double d2vdx2,
                                                    const su2double d2vdy2,
                                                    const su2double d2vdz2,
                                                    const su2double d2vdxdy,
                                                    const su2double d2vdxdz,
                                                    const su2double d2vdydz,
                                                    const su2double d2wdx2,
                                                    const su2double d2wdy2,
                                                    const su2double d2wdz2,
                                                    const su2double d2wdxdy,
                                                    const su2double d2wdxdz,
                                                    const su2double d2wdydz,
                                                    const su2double lenScale,
                                                    const su2double distToWall,
                                                          su2double &dMuTdx,
                                                          su2double &dMuTdy,
                                                          su2double &dMuTdz) {
  SU2_MPI::Error("Not implemented yet", CURRENT_FUNCTION);
}

inline CVremanModel::CVremanModel(void) : CSGSModel() {

  /* const_Vreman = 2.5*Cs*Cs where Cs is the Smagorinsky constant */
  constVreman = 0.07;
}

inline CVremanModel::~CVremanModel(void){}

inline su2double CVremanModel::ComputeEddyViscosity2D(const su2double rho,
                                                     const su2double dudx,
                                                     const su2double dudy,
                                                     const su2double dvdx,
                                                     const su2double dvdy,
                                                     const su2double lenScale,
                                                     const su2double distToWall) {
  SU2_MPI::Error("Not implemented yet", CURRENT_FUNCTION);
  return 0;
}

inline su2double CVremanModel::ComputeEddyViscosity3D(const su2double rho,
                                                     const su2double dudx,
                                                     const su2double dudy,
                                                     const su2double dudz,
                                                     const su2double dvdx,
                                                     const su2double dvdy,
                                                     const su2double dvdz,
                                                     const su2double dwdx,
                                                     const su2double dwdy,
                                                     const su2double dwdz,
                                                     const su2double lenScale,
                                                     const su2double distToWall) {

  su2double alpha11 = dudx;
  su2double alpha22 = dvdy;
  su2double alpha33 = dwdz;

  //Check if it is necessary to remove the trace.
  const su2double tmp = (alpha11 + alpha22 + alpha33)/3.0;
  alpha11 -= tmp;
  alpha22 -= tmp;
  alpha33 -= tmp;

  const su2double lenScale2 = lenScale * lenScale;
  const su2double alpha12 = dudy;
  const su2double alpha13 = dudz;
  const su2double alpha23 = dvdz;

  const su2double alpha21 = dvdx;
  const su2double alpha31 = dwdx;
  const su2double alpha32 = dwdy;

  const su2double beta11  = lenScale2*alpha11*alpha11 + lenScale2*alpha12*alpha12 + lenScale2*alpha13*alpha13 ;
  const su2double beta12  = lenScale2*alpha11*alpha21 + lenScale2*alpha12*alpha22 + lenScale2*alpha13*alpha23 ;
  const su2double beta13  = lenScale2*alpha11*alpha31 + lenScale2*alpha12*alpha32 + lenScale2*alpha13*alpha33 ;
  const su2double beta22  = lenScale2*alpha21*alpha21 + lenScale2*alpha22*alpha22 + lenScale2*alpha23*alpha23 ;
  const su2double beta23  = lenScale2*alpha21*alpha31 + lenScale2*alpha22*alpha32 + lenScale2*alpha23*alpha33 ;
  const su2double beta33  = lenScale2*alpha31*alpha31 + lenScale2*alpha32*alpha32 + lenScale2*alpha33*alpha33 ;

  su2double b = beta11*beta22-beta12*beta12+beta11*beta33-beta13*beta13+beta22*beta33-beta23*beta23;
            b = (b + fabs(b))*0.5;
  const su2double denon    = alpha11*alpha11+alpha22*alpha22+alpha33*alpha33 +
                            alpha12*alpha12+alpha13*alpha13+alpha23*alpha23 +
                            alpha21*alpha21+alpha31*alpha31+alpha32*alpha32;

  const su2double nuEddyVreman = sqrt(b/(denon+1.0E-20));

 /* Return the SGS dynamic viscosity. */
 return rho*constVreman*nuEddyVreman;

}

inline void CVremanModel::ComputeGradEddyViscosity2D(const su2double rho,
                                                    const su2double drhodx,
                                                    const su2double drhody,
                                                    const su2double dudx,
                                                    const su2double dudy,
                                                    const su2double dvdx,
                                                    const su2double dvdy,
                                                    const su2double d2udx2,
                                                    const su2double d2udy2,
                                                    const su2double d2udxdy,
                                                    const su2double d2vdx2,
                                                    const su2double d2vdy2,
                                                    const su2double d2vdxdy,
                                                    const su2double lenScale,
                                                    const su2double distToWall,
                                                    su2double &dMuTdx,
                                                    su2double &dMuTdy) {
  SU2_MPI::Error("Not implemented yet", CURRENT_FUNCTION);
}

inline void CVremanModel::ComputeGradEddyViscosity3D(const su2double rho,
                                                    const su2double drhodx,
                                                    const su2double drhody,
                                                    const su2double drhodz,
                                                    const su2double dudx,
                                                    const su2double dudy,
                                                    const su2double dudz,
                                                    const su2double dvdx,
                                                    const su2double dvdy,
                                                    const su2double dvdz,
                                                    const su2double dwdx,
                                                    const su2double dwdy,
                                                    const su2double dwdz,
                                                    const su2double d2udx2,
                                                    const su2double d2udy2,
                                                    const su2double d2udz2,
                                                    const su2double d2udxdy,
                                                    const su2double d2udxdz,
                                                    const su2double d2udydz,
                                                    const su2double d2vdx2,
                                                    const su2double d2vdy2,
                                                    const su2double d2vdz2,
                                                    const su2double d2vdxdy,
                                                    const su2double d2vdxdz,
                                                    const su2double d2vdydz,
                                                    const su2double d2wdx2,
                                                    const su2double d2wdy2,
                                                    const su2double d2wdz2,
                                                    const su2double d2wdxdy,
                                                    const su2double d2wdxdz,
                                                    const su2double d2wdydz,
                                                    const su2double lenScale,
                                                    const su2double distToWall,
                                                    su2double &dMuTdx,
                                                    su2double &dMuTdy,
                                                    su2double &dMuTdz) {
  SU2_MPI::Error("Not implemented yet", CURRENT_FUNCTION);
}
