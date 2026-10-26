/*!
 * \file CFEM_DG_NSSolver.cpp
 * \brief Main subroutines for solving finite element Navier-Stokes flow problems
 * \author J. Alonso, E. van der Weide, T. Economon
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


#include "../../include/solvers/CFEM_DG_NSSolver.hpp"
#include "../../../Common/include/toolboxes/printing_toolbox.hpp"

enum {
SIZE_ARR_NORM = 8
};

CFEMDGNSSolver::CFEMDGNSSolver() : CFEMDGEulerSolver() {
  SU2_ZONE_SCOPED

  /*--- Basic array initialization ---*/
  cdVisc  = nullptr; clVisc  = nullptr; csfVisc = nullptr; cEffVisc = nullptr;
  cMxVisc = nullptr; cMyVisc = nullptr; cMzVisc = nullptr;
  cFxVisc = nullptr; cFyVisc = nullptr; cFzVisc = nullptr;

  /*--- Surface-based array initialization ---*/
  surfaceCLVisc  = nullptr; surfaceCDVisc  = nullptr; surfaceCSFVisc = nullptr; surfaceCEffVisc = nullptr;
  surfaceCFxVisc = nullptr; surfaceCFyVisc = nullptr; surfaceCFzVisc = nullptr;
  surfaceCMxVisc = nullptr; surfaceCMyVisc = nullptr; surfaceCMzVisc = nullptr;
  maxHeatFluxVisc = nullptr; heatVisc = nullptr;

  /*--- Set the SGS model to NULL and indicate that no SGS model is used. ---*/
  sgsModel     = nullptr;
  sgsModelUsed = false;
}

CFEMDGNSSolver::CFEMDGNSSolver(CGeometry *geometry, CConfig *config, unsigned short iMesh)
 : CFEMDGEulerSolver(geometry, config, iMesh) {
  SU2_ZONE_SCOPED

  /*--- Array initialization ---*/
  cdVisc = nullptr;  clVisc = nullptr;  csfVisc = nullptr; cEffVisc = nullptr;
  cMxVisc = nullptr; cMyVisc = nullptr; cMzVisc = nullptr;
  cFxVisc = nullptr; cFyVisc = nullptr; cFzVisc = nullptr;

  surfaceCLVisc  = nullptr; surfaceCDVisc = nullptr;  surfaceCSFVisc = nullptr; surfaceCEffVisc = nullptr;
  surfaceCFxVisc = nullptr; surfaceCFyVisc = nullptr; surfaceCFzVisc = nullptr;
  surfaceCMxVisc = nullptr; surfaceCMyVisc = nullptr; surfaceCMzVisc = nullptr;
  maxHeatFluxVisc = nullptr; heatVisc = nullptr;

  /*--- Initialize the solution and right hand side vectors for storing
   the residuals and updating the solution (always needed even for
   explicit schemes). ---*/

  //LinSysSol.Initialize(nPoint, nPointDomain, nVar, 0.0);
  //LinSysRes.Initialize(nPoint, nPointDomain, nVar, 0.0);

  /*--- Non dimensional coefficients ---*/
  cdVisc       = new su2double[nMarker];
  clVisc       = new su2double[nMarker];
  csfVisc      = new su2double[nMarker];
  cMxVisc      = new su2double[nMarker];
  cMyVisc      = new su2double[nMarker];
  cMzVisc      = new su2double[nMarker];
  cEffVisc     = new su2double[nMarker];
  cFxVisc      = new su2double[nMarker];
  cFyVisc      = new su2double[nMarker];
  cFzVisc      = new su2double[nMarker];

  surfaceCLVisc   = new su2double[config->GetnMarkerMonitoring()];
  surfaceCDVisc   = new su2double[config->GetnMarkerMonitoring()];
  surfaceCSFVisc  = new su2double[config->GetnMarkerMonitoring()];
  surfaceCEffVisc = new su2double[config->GetnMarkerMonitoring()];
  surfaceCFxVisc  = new su2double[config->GetnMarkerMonitoring()];
  surfaceCFyVisc  = new su2double[config->GetnMarkerMonitoring()];
  surfaceCFzVisc  = new su2double[config->GetnMarkerMonitoring()];
  surfaceCMxVisc  = new su2double[config->GetnMarkerMonitoring()];
  surfaceCMyVisc  = new su2double[config->GetnMarkerMonitoring()];
  surfaceCMzVisc  = new su2double[config->GetnMarkerMonitoring()];

  heatVisc        = new su2double[nMarker];
  maxHeatFluxVisc = new su2double[nMarker];

  /*--- Init total coefficients ---*/

  totalCD   = 0.0; totalCL  = 0.0; totalCSF = 0.0;
  totalCMx  = 0.0; totalCMy = 0.0; totalCMz = 0.0;
  totalCEff = 0.0;
  totalCFx  = 0.0; totalCFy = 0.0; totalCFz = 0.0;

  /*--- Read farfield conditions from config ---*/

  viscosityInf = config->GetViscosityFreeStreamND();
  prandtlLam   = config->GetPrandtlLam();
  prandtlTurb  = config->GetPrandtlTurb();
  tkeInf       = config->GetTkeFreeStreamND();

  /*--- Set the SGS model in case an LES simulation is carried out ---*/

  if(config->GetKindSolver() == MainSolver::FEM_LES) {

    /* Make a distinction between the SGS models used and set SGSModel and
       SGSModelUsed accordingly. */
    switch( config->GetKindSGSModel() ) {

      case TurbSgsModel::IMPLICIT_LES:
        sgsModel     = nullptr;
        sgsModelUsed = false;
        break;

      case TurbSgsModel::SMAGORINSKY:
        sgsModel     = new CSmagorinskyModel;
        sgsModelUsed = true;
        break;

      case TurbSgsModel::WALE:
        sgsModel     = new CWALEModel;
        sgsModelUsed = true;
        break;

      case TurbSgsModel::VREMAN:
        sgsModel     = new CVremanModel;
        sgsModelUsed = true;
        break;

      default:
        SU2_MPI::Error("Unknown SGS model encountered", CURRENT_FUNCTION);
    }
  }
  else {

    /* No LES, so no SGS model needed.
       Set the pointer to NULL and the boolean to false. */
    sgsModel     = nullptr;
    sgsModelUsed = false;
  }
}

CFEMDGNSSolver::~CFEMDGNSSolver() {
  SU2_ZONE_SCOPED

        delete [] cdVisc;
        delete [] clVisc;
       delete [] csfVisc;
       delete [] cMxVisc;
       delete [] cMyVisc;
       delete [] cMzVisc;
       delete [] cFxVisc;
       delete [] cFyVisc;
       delete [] cFzVisc;
      delete [] cEffVisc;

    delete [] surfaceCLVisc;
    delete [] surfaceCDVisc;
   delete [] surfaceCSFVisc;
  delete [] surfaceCEffVisc;
   delete [] surfaceCFxVisc;
   delete [] surfaceCFyVisc;
   delete [] surfaceCFzVisc;
   delete [] surfaceCMxVisc;
   delete [] surfaceCMyVisc;
   delete [] surfaceCMzVisc;

   delete [] heatVisc;
   delete [] maxHeatFluxVisc;

  delete sgsModel;
}

void CFEMDGNSSolver::FrictionForces(const CGeometry* geometry, const CConfig* config) {
  SU2_ZONE_SCOPED

  /* Allocate the memory for the work array and initialize it to zero to avoid
     warnings in debug mode  about uninitialized memory when padding is applied. */
  vector<su2double> workArrayVec(sizeWorkArray, 0.0);
  su2double *workArray = workArrayVec.data();

  /*--------------------------------------------------------------------------*/
  /*--- The skin friction is computed using the laminar viscosity and      ---*/
  /*--- velocity gradients. This is correct when integration to the wall   ---*/
  /*--- is performed, but not when wall functions are used. Hence, this    ---*/
  /*--- function must be modified when wall functions are implemented.     ---*/
  /*--------------------------------------------------------------------------*/

  /* Determine the number of faces that are treated simultaneously
     in the matrix products to obtain good gemm performance. */
  const unsigned short nPadInput  = config->GetSizeMatMulPadding();
  const unsigned short nFaceSimul = nPadInput/nVar;

  /* Determine the minimum padded size in the matrix multiplications, which
     corresponds to 64 byte alignment. */
  const unsigned short nPadMin = 64/sizeof(passivedouble);

  /* Constant factor present in the heat flux vector. */
  const su2double factHeatFluxLam = gamma/prandtlLam;

  /*--- Get the information of the angle of attack, reference area, etc. ---*/
  const su2double alpha        = config->GetAoA()*PI_NUMBER/180.0;
  const su2double beta         = config->GetAoS()*PI_NUMBER/180.0;
  const su2double refLength    = config->GetRefLength();
  auto origin      = config->GetRefOriginMoment(0);

  /*--- Evaluate reference values for non-dimensionalization. ---*/
  const su2double refHeatFlux = config->GetHeatFluxRef();

  const su2double factor = 1.0 / aeroCoeffForceRef;

  /*--- Variables initialization ---*/
  allBoundCDVisc = 0.0;  allBoundCLVisc  = 0.0; allBoundCSFVisc = 0.0;
  allBoundCMxVisc = 0.0; allBoundCMyVisc = 0.0; allBoundCMzVisc = 0.0;
  allBoundCFxVisc = 0.0; allBoundCFyVisc = 0.0; allBoundCFzVisc = 0.0;

  allBoundHeatFluxVisc = 0.0; allBoundMaxHeatFluxVisc = 0.0; allBoundCEffVisc = 0.0;

  for(unsigned short iMarkerMonitoring=0; iMarkerMonitoring<config->GetnMarkerMonitoring(); ++iMarkerMonitoring) {
    surfaceCLVisc[iMarkerMonitoring]  = 0.0; surfaceCDVisc[iMarkerMonitoring]   = 0.0;
    surfaceCSFVisc[iMarkerMonitoring] = 0.0; surfaceCEffVisc[iMarkerMonitoring] = 0.0;
    surfaceCFxVisc[iMarkerMonitoring] = 0.0; surfaceCFyVisc[iMarkerMonitoring]  = 0.0;
    surfaceCFzVisc[iMarkerMonitoring] = 0.0; surfaceCMxVisc[iMarkerMonitoring]  = 0.0;
    surfaceCMyVisc[iMarkerMonitoring] = 0.0; surfaceCMzVisc[iMarkerMonitoring]  = 0.0;
  }

  /*--- Loop over the Navier-Stokes markers ---*/
  for(unsigned short iMarker=0; iMarker<nMarker; ++iMarker) {

    /* Check if this boundary must be monitored. */
    const unsigned short monitoring = config->GetMarkerAllMonitoring(iMarker);
    if(monitoring == YES) {

      /* Easier storage of the boundary condition. */
      const unsigned short boundary = config->GetMarkerAllKindBC(iMarker);

      /*--- Obtain the origin for the moment computation for a particular marker ---*/
      for(unsigned short iMarkerMonitoring=0; iMarkerMonitoring<config->GetnMarkerMonitoring();
                       ++iMarkerMonitoring) {
        string monitoringTag = config->GetMarkerMonitoringTagBound(iMarkerMonitoring);
        string markerTag     = config->GetMarkerAllTagBound(iMarker);
        if (markerTag == monitoringTag)
          origin = config->GetRefOriginMoment(iMarkerMonitoring);
      }

      /* Check for a boundary for which the viscous forces must be computed. */
      if((boundary == HEAT_FLUX) || (boundary == ISOTHERMAL)) {

        /*--- Determine the prescribed heat flux or prescribed temperature. ---*/
        bool heatFluxPrescribed = false, temperaturePrescribed = false;
        su2double wallHeatFlux = 0.0, wallTemperature = 0.0;

        const string markerTag = config->GetMarkerAllTagBound(iMarker);
        if(boundary == HEAT_FLUX) {
          heatFluxPrescribed = true;
          wallHeatFlux       = config->GetWallHeatFlux(markerTag);
        }
        else {
          temperaturePrescribed = true;
          wallTemperature       = config->GetIsothermalTemperature(markerTag)
                                 / config->GetTemperatureRef();
        }

        /*--- Forces initialization at each Marker ---*/
        cdVisc[iMarker]  = 0.0; clVisc[iMarker]  = 0.0; csfVisc[iMarker] = 0.0;
        cMxVisc[iMarker] = 0.0; cMyVisc[iMarker] = 0.0; cMzVisc[iMarker] = 0.0;
        cFxVisc[iMarker] = 0.0; cFyVisc[iMarker] = 0.0; cFzVisc[iMarker] = 0.0;

        heatVisc[iMarker]  = 0.0; maxHeatFluxVisc[iMarker] = 0.0; cEffVisc[iMarker] = 0.0;

        su2double forceViscous[]  = {0.0, 0.0, 0.0};
        su2double momentViscous[] = {0.0, 0.0, 0.0};

        /* Easier storage of the boundary faces for this boundary marker. */
        const unsigned long      nSurfElem = boundaries[iMarker].surfElem.size();
        const CSurfaceElementFEM *surfElem = boundaries[iMarker].surfElem.data();

        /* Check if a wall treatment is used. */
        if( boundaries[iMarker].wallModel ) {

          /*--- Wall treatment is used, so the wall shear stress and heat flux
                are computed using the wall model. As the interpolation of data
                of the exchange point is different for each element, it is not
                possible to treat multiple faces simultaneously. So here just
                a loop over the number of faces is carried out. ---*/
          for(unsigned long l=0; l<nSurfElem; ++l) {

            /* Get the required information from the corresponding standard face. */
            const unsigned short ind  = surfElem[l].indStandardElement;
            const su2double *weights  = standardBoundaryFacesSol[ind].GetWeightsIntegration();

            /* Loop over the donors for this boundary face. */
            for(unsigned long j=0; j<surfElem[l].donorsWallFunction.size(); ++j) {

              /* Easier storage of the element ID of the donor and set the pointer
                 where the solution of this element starts. Note that VecWorkSolDOFs
                 must be used and not VecSolDOFs, because it is possible that a donor
                 is a halo element, which are not stored in VecSolDOFs. */
              const unsigned long  donorID   = surfElem[l].donorsWallFunction[j];
              const unsigned short timeLevel = volElem[donorID].timeLevel;
              const unsigned short nDOFsElem = volElem[donorID].nDOFsSol;
              const su2double *solDOFsElem   = vecWorkSolDOFs[timeLevel].data()
                                             + nVar*volElem[donorID].offsetDOFsSolThisTimeLevel;

              /* Determine the number of integration points for this donor and
                 interpolate the solution for the corresponding exchange points. */
              const unsigned short nIntThisDonor = surfElem[l].nIntPerWallFunctionDonor[j+1]
                                                 - surfElem[l].nIntPerWallFunctionDonor[j];

              blasFunctions->Gemm(nIntThisDonor, nVar, nDOFsElem, surfElem[l].matWallFunctionDonor[j].data(),
                                  solDOFsElem, workArray, config);

              /* Loop over the integration points for this donor element. */
              for(unsigned short i=surfElem[l].nIntPerWallFunctionDonor[j];
                                 i<surfElem[l].nIntPerWallFunctionDonor[j+1]; ++i) {

                /* Easier storage of the actual integration point. */
                const unsigned short ii = surfElem[l].intPerWallFunctionDonor[i];

                /* Determine the normal, wall velocity and coordinates
                   for this integration point. */
                const su2double *normals = surfElem[l].metricNormalsFace.data() + ii*(nDim+1);
                const su2double *gridVel = surfElem[l].gridVelocities.data() + ii*nDim;
                const su2double *coord   = surfElem[l].coorIntegrationPoints.data() + ii*nDim;

                /* Determine the velocities and pressure in the exchange point. */
                const su2double *solInt = workArray
                                        + nVar*(i-surfElem[l].nIntPerWallFunctionDonor[j]);

                su2double rhoInv = 1.0/solInt[0];
                su2double vel[]  = {0.0, 0.0, 0.0};
                for(unsigned short k=0; k<nDim; ++k) vel[k] = rhoInv*solInt[k+1];

                su2double vel2Mag = vel[0]*vel[0] + vel[1]*vel[1] + vel[2]*vel[2];
                su2double eInt    = rhoInv*solInt[nVar-1] - 0.5*vel2Mag;

                fluidModel->SetTDStateRhoe(solInt[0], eInt);
                const su2double pressure = fluidModel->GetPressure();
                const su2double temperature = fluidModel->GetTemperature();
                const su2double laminarViscosity= fluidModel->GetLaminarViscosity();

                /* Subtract the prescribed wall velocity, i.e. grid velocity
                   from the velocity in the exchange point. */
                for(unsigned short k=0; k<nDim; ++k) vel[k] -= gridVel[k];

                /* Determine the tangential velocity by subtracting the normal
                   velocity component. */
                su2double velNorm = 0.0;
                for(unsigned short k=0; k<nDim; ++k) velNorm += normals[k]*vel[k];
                for(unsigned short k=0; k<nDim; ++k) vel[k]  -= normals[k]*velNorm;

                /* Determine the magnitude of the tangential velocity as well
                   as its direction (unit vector). */
                su2double velTan = sqrt(vel[0]*vel[0] + vel[1]*vel[1] + vel[2]*vel[2]);
                velTan = max(velTan,1.e-25);

                su2double dirTan[] = {0.0, 0.0, 0.0};
                for(unsigned short k=0; k<nDim; ++k) dirTan[k] = vel[k]/velTan;

                /* Compute the wall shear stress and heat flux vector using
                   the wall model. */
                su2double tauWall, qWall, viscosityWall, kOverCvWall;

                boundaries[iMarker].wallModel->WallShearStressAndHeatFlux(temperature, velTan,
                                                                          laminarViscosity, pressure,
                                                                          wallHeatFlux, heatFluxPrescribed,
                                                                          wallTemperature, temperaturePrescribed,
                                                                          fluidModel, tauWall, qWall,
                                                                          viscosityWall, kOverCvWall);

                /* Update the viscous forces and moments. Note that the force direction
                   is the direction of the tangential velocity. */
                const su2double dForceMag = tauWall*weights[ii]*normals[nDim]*factor;
                su2double dForces[] = {0.0, 0.0, 0.0}, dCoor[] = {0.0, 0.0, 0.0};
                for(unsigned short k=0; k<nDim; ++k) {
                  dCoor[k]         = coord[k] - origin[k];
                  dForces[k]       = dForceMag*dirTan[k];
                  forceViscous[k] += dForces[k];
                }

                if(nDim == 2) {
                  momentViscous[2] += (dForces[1]*dCoor[0] - dForces[0]*dCoor[1])/refLength;
                }
                else {
                  momentViscous[0] += (dForces[2]*dCoor[1] - dForces[1]*dCoor[2])/refLength;
                  momentViscous[1] += (dForces[0]*dCoor[2] - dForces[2]*dCoor[0])/refLength;
                  momentViscous[2] += (dForces[1]*dCoor[0] - dForces[0]*dCoor[1])/refLength;
                }

                /* Update the heat flux and maximum heat flux for this marker. */
                heatVisc[iMarker]       += qWall*weights[i]*normals[nDim];
                maxHeatFluxVisc[iMarker] = max(maxHeatFluxVisc[iMarker], fabs(qWall));
              }
            }
          }

        } else {

          /*--- Integration to the wall is used so the wall data must be computed.
                Loop over the faces of this boundary. Multiple faces are treated
                simultaneously to improve the performance of the matrix
                multiplications. As a consequence, the update of the counter l
                happens at the end of this loop section. ---*/
          for(unsigned long l=0; l<nSurfElem;) {

            /* Determine the end index for this chunk of faces and the padded
               N value in the gemm computations. */
            unsigned long lEnd;
            unsigned short ind, llEnd, nPad;

            MetaDataChunkOfElem(surfElem, l, nSurfElem, nFaceSimul,
                                nPadMin, lEnd, ind, llEnd, nPad);

            /* Get the required information from the corresponding standard face. */
            const unsigned short nInt      = standardBoundaryFacesSol[ind].GetNIntegration();
            const unsigned short nDOFsFace = standardBoundaryFacesSol[ind].GetNDOFsFace();
            const unsigned short nDOFsElem = standardBoundaryFacesSol[ind].GetNDOFsElem();
            const su2double *basisFace     = standardBoundaryFacesSol[ind].GetBasisFaceIntegration();
            const su2double *derBasisElem  = standardBoundaryFacesSol[ind].GetMatDerBasisElemIntegration();
            const su2double *weights       = standardBoundaryFacesSol[ind].GetWeightsIntegration();

            /* Set the pointers for the local work arrays. */
            su2double *solInt     = workArray;
            su2double *gradSolInt = solInt     + nPad*nInt;
            su2double *solCopy    = gradSolInt + nPad*nInt*nDim;

            /* Loop over the faces that are treated simultaneously. */
            for(unsigned short ll=0; ll<llEnd; ++ll) {
              const unsigned short llNVar = ll*nVar;

              /* Easier storage of the doFs of the face. */
              const unsigned long *doFs = surfElem[l+ll].doFsSolFace.data();

              /* Copy the solution of the doFs of the face such that it is
                 contiguous in memory. */
              for(unsigned short i=0; i<nDOFsFace; ++i) {
                const su2double *solDOF = vecSolDOFs.data() + nVar*doFs[i];
                su2double       *sol    = solCopy + nPad*i + llNVar;
                for(unsigned short mm=0; mm<nVar; ++mm)
                  sol[mm] = solDOF[mm];
              }
            }

            /* Call the general function to carry out the matrix product to determine
               the solution in the integration points. */
            blasFunctions->Gemm(nInt, nPad, nDOFsFace, basisFace, solCopy, solInt, config);

            /*--- Store the solution of the doFs of the adjacent elements in contiguous
                  memory such that the function blasFunctions->gemm can be used to compute
                  the gradients solution variables in the integration points of the face. ---*/
            for(unsigned short ll=0; ll<llEnd; ++ll) {
              const unsigned short llNVar = ll*nVar;
              const unsigned long  lll    = l + ll;

              for(unsigned short i=0; i<nDOFsElem; ++i) {
                const su2double *solDOF = vecSolDOFs.data() + nVar*surfElem[lll].doFsSolElement[i];
                su2double       *sol    = solCopy + nPad*i + llNVar;
                for(unsigned short mm=0; mm<nVar; ++mm)
                  sol[mm] = solDOF[mm];
              }
            }

            /* Compute the gradients in the integration points. Call the general function to
               carry out the matrix product. */
            blasFunctions->Gemm(nInt*nDim, nPad, nDOFsElem, derBasisElem, solCopy, gradSolInt, config);

            /* Determine the offset between r- and -s-derivatives, which is also the
               offset between s- and t-derivatives. */
            const unsigned short offDeriv = nPad*nInt;

            /* Make a distinction between two and three space dimensions
               in order to have the most efficient code. */
            switch( nDim ) {

              case 2: {

                /* Two dimensional simulation. Loop over the number of faces treated
                   simultaneously. */
                for(unsigned short ll=0; ll<llEnd; ++ll) {
                  const unsigned short llNVar = ll*nVar;
                  const unsigned long  lll    = l + ll;

                  /* Loop over the integration points of this surface element. */
                  for(unsigned short i=0; i<nInt; ++i) {

                    /* Easier storage of the solution, its gradients, the normals,
                       the metric terms and the coordinates of this integration point. */
                    const su2double *sol         = solInt     + i*nPad + llNVar;
                    const su2double *solDOFDr    = gradSolInt + i*nPad + llNVar;
                    const su2double *solDOFDs    = solDOFDr   + offDeriv;
                    const su2double *normals     = surfElem[lll].metricNormalsFace.data()
                                                 + i*(nDim+1);
                    const su2double *metricTerms = surfElem[lll].metricCoorDerivFace.data()
                                                 + i*nDim*nDim;
                    const su2double *coord       = surfElem[lll].coorIntegrationPoints.data()
                                                 + i*nDim;

                    /* Easier storage of the metric terms. */
                    const su2double drdx = metricTerms[0];
                    const su2double drdy = metricTerms[1];
                    const su2double dsdx = metricTerms[2];
                    const su2double dsdy = metricTerms[3];

                    /* Compute the Cartesian gradients of the solution. */
                    const su2double drhodx = solDOFDr[0]*drdx + solDOFDs[0]*dsdx;
                    const su2double drudx  = solDOFDr[1]*drdx + solDOFDs[1]*dsdx;
                    const su2double drvdx  = solDOFDr[2]*drdx + solDOFDs[2]*dsdx;
                    const su2double drEdx  = solDOFDr[3]*drdx + solDOFDs[3]*dsdx;

                    const su2double drhody = solDOFDr[0]*drdy + solDOFDs[0]*dsdy;
                    const su2double drudy  = solDOFDr[1]*drdy + solDOFDs[1]*dsdy;
                    const su2double drvdy  = solDOFDr[2]*drdy + solDOFDs[2]*dsdy;
                    const su2double drEdy  = solDOFDr[3]*drdy + solDOFDs[3]*dsdy;

                    /* Compute the velocities and static energy in this
                       integration point. */
                    const su2double densityInv   = 1.0/sol[0];
                    const su2double u            = densityInv*sol[1];
                    const su2double v            = densityInv*sol[2];
                    const su2double totalEnergy  = densityInv*sol[3];
                    const su2double staticEnergy = totalEnergy - 0.5*(u*u + v*v);

                    /* Compute the Cartesian gradients of the velocities and
                       static energy in this integration point and also the
                       divergence of the velocity. */
                    const su2double dudx = densityInv*(drudx - u*drhodx);
                    const su2double dudy = densityInv*(drudy - u*drhody);

                    const su2double dvdx = densityInv*(drvdx - v*drhodx);
                    const su2double dvdy = densityInv*(drvdy - v*drhody);

                    const su2double dStaticEnergydx = densityInv*(drEdx - totalEnergy*drhodx)
                                                    - u*dudx - v*dvdx;
                    const su2double dStaticEnergydy = densityInv*(drEdy - totalEnergy*drhody)
                                                    - u*dudy - v*dvdy;
                    const su2double divVel = dudx + dvdy;

                    /* Compute the laminar viscosity. */
                    fluidModel->SetTDStateRhoe(sol[0], staticEnergy);
                    const su2double viscosityLam = fluidModel->GetLaminarViscosity();

                    /* Set the value of the second viscosity and compute the
                       divergence term in the viscous normal stresses. */
                    const su2double lambda     = -TWO3*viscosityLam;
                    const su2double lamDivTerm =  lambda*divVel;

                    /* Compute the viscous stress tensor and the normal flux.
                       Note that there is a plus sign for the heat flux, because
                       the normal points into the geometry. */
                    const su2double tauxx = 2.0*viscosityLam*dudx + lamDivTerm;
                    const su2double tauyy = 2.0*viscosityLam*dvdy + lamDivTerm;
                    const su2double tauxy = viscosityLam*(dudy + dvdx);

                    const su2double qHeatNorm = viscosityLam*factHeatFluxLam
                                              * (dStaticEnergydx*normals[0]
                                              +  dStaticEnergydy*normals[1]);

                    /* Update the viscous force and moment. Note that the normal
                       points into the geometry, hence the minus sign for the stress. */
                    const su2double scaleFac =  weights[i]*normals[nDim]*factor;
                    const su2double fx       = -scaleFac*(tauxx*normals[0] + tauxy*normals[1]);
                    const su2double fy       = -scaleFac*(tauxy*normals[0] + tauyy*normals[1]);

                    forceViscous[0] += fx;
                    forceViscous[1] += fy;

                    const su2double dx = coord[0] - origin[0];
                    const su2double dy = coord[1] - origin[1];

                    momentViscous[2] += (fy*dx - fx*dy)/refLength;

                    /* Update the heat flux and maximum heat flux for this marker. */
                    heatVisc[iMarker] += qHeatNorm*weights[i]*normals[nDim]*refHeatFlux;
                    maxHeatFluxVisc[iMarker] = max(maxHeatFluxVisc[iMarker], fabs(qHeatNorm));
                  }
                }

                break;
              }

              /*------------------------------------------------------------------*/

              case 3: {

                /* Three dimensional simulation. Loop over the number of faces treated
                   simultaneously. */
                for(unsigned short ll=0; ll<llEnd; ++ll) {
                  const unsigned short llNVar = ll*nVar;
                  const unsigned long  lll    = l + ll;

                  /* Loop over the integration points of this surface element. */
                  for(unsigned short i=0; i<nInt; ++i) {

                    /* Easier storage of the solution, its gradients, the normals,
                       the metric terms and the coordinates of this integration point. */
                    const su2double *sol         = solInt     + i*nPad + llNVar;
                    const su2double *solDOFDr    = gradSolInt + i*nPad + llNVar;
                    const su2double *solDOFDs    = solDOFDr   + offDeriv;
                    const su2double *solDOFDt    = solDOFDs   + offDeriv;
                    const su2double *normals     = surfElem[lll].metricNormalsFace.data()
                                                 + i*(nDim+1);
                    const su2double *metricTerms = surfElem[lll].metricCoorDerivFace.data()
                                                 + i*nDim*nDim;
                    const su2double *coord       = surfElem[lll].coorIntegrationPoints.data()
                                                 + i*nDim;

                    /* Easier storage of the metric terms. */
                    const su2double drdx = metricTerms[0];
                    const su2double drdy = metricTerms[1];
                    const su2double drdz = metricTerms[2];

                    const su2double dsdx = metricTerms[3];
                    const su2double dsdy = metricTerms[4];
                    const su2double dsdz = metricTerms[5];

                    const su2double dtdx = metricTerms[6];
                    const su2double dtdy = metricTerms[7];
                    const su2double dtdz = metricTerms[8];

                    /* Compute the Cartesian gradients of the solution. */
                    const su2double drhodx = solDOFDr[0]*drdx + solDOFDs[0]*dsdx + solDOFDt[0]*dtdx;
                    const su2double drudx  = solDOFDr[1]*drdx + solDOFDs[1]*dsdx + solDOFDt[1]*dtdx;
                    const su2double drvdx  = solDOFDr[2]*drdx + solDOFDs[2]*dsdx + solDOFDt[2]*dtdx;
                    const su2double drwdx  = solDOFDr[3]*drdx + solDOFDs[3]*dsdx + solDOFDt[3]*dtdx;
                    const su2double drEdx  = solDOFDr[4]*drdx + solDOFDs[4]*dsdx + solDOFDt[4]*dtdx;

                    const su2double drhody = solDOFDr[0]*drdy + solDOFDs[0]*dsdy + solDOFDt[0]*dtdy;
                    const su2double drudy  = solDOFDr[1]*drdy + solDOFDs[1]*dsdy + solDOFDt[1]*dtdy;
                    const su2double drvdy  = solDOFDr[2]*drdy + solDOFDs[2]*dsdy + solDOFDt[2]*dtdy;
                    const su2double drwdy  = solDOFDr[3]*drdy + solDOFDs[3]*dsdy + solDOFDt[3]*dtdy;
                    const su2double drEdy  = solDOFDr[4]*drdy + solDOFDs[4]*dsdy + solDOFDt[4]*dtdy;

                    const su2double drhodz = solDOFDr[0]*drdz + solDOFDs[0]*dsdz + solDOFDt[0]*dtdz;
                    const su2double drudz  = solDOFDr[1]*drdz + solDOFDs[1]*dsdz + solDOFDt[1]*dtdz;
                    const su2double drvdz  = solDOFDr[2]*drdz + solDOFDs[2]*dsdz + solDOFDt[2]*dtdz;
                    const su2double drwdz  = solDOFDr[3]*drdz + solDOFDs[3]*dsdz + solDOFDt[3]*dtdz;
                    const su2double drEdz  = solDOFDr[4]*drdz + solDOFDs[4]*dsdz + solDOFDt[4]*dtdz;

                    /* Compute the velocities and static energy in this
                       integration point. */
                    const su2double densityInv   = 1.0/sol[0];
                    const su2double u            = densityInv*sol[1];
                    const su2double v            = densityInv*sol[2];
                    const su2double w            = densityInv*sol[3];
                    const su2double totalEnergy  = densityInv*sol[4];
                    const su2double staticEnergy = totalEnergy - 0.5*(u*u + v*v + w*w);

                    /* Compute the Cartesian gradients of the velocities and
                       static energy in this integration point and also the
                       divergence of the velocity. */
                    const su2double dudx = densityInv*(drudx - u*drhodx);
                    const su2double dudy = densityInv*(drudy - u*drhody);
                    const su2double dudz = densityInv*(drudz - u*drhodz);

                    const su2double dvdx = densityInv*(drvdx - v*drhodx);
                    const su2double dvdy = densityInv*(drvdy - v*drhody);
                    const su2double dvdz = densityInv*(drvdz - v*drhodz);

                    const su2double dwdx = densityInv*(drwdx - w*drhodx);
                    const su2double dwdy = densityInv*(drwdy - w*drhody);
                    const su2double dwdz = densityInv*(drwdz - w*drhodz);

                    const su2double dStaticEnergydx = densityInv*(drEdx - totalEnergy*drhodx)
                                                    - u*dudx - v*dvdx - w*dwdx;
                    const su2double dStaticEnergydy = densityInv*(drEdy - totalEnergy*drhody)
                                                    - u*dudy - v*dvdy - w*dwdy;
                    const su2double dStaticEnergydz = densityInv*(drEdz - totalEnergy*drhodz)
                                                    - u*dudz - v*dvdz - w*dwdz;
                    const su2double divVel = dudx + dvdy + dwdz;

                    /* Compute the laminar viscosity. */
                    fluidModel->SetTDStateRhoe(sol[0], staticEnergy);
                    const su2double viscosityLam = fluidModel->GetLaminarViscosity();

                    /* Set the value of the second viscosity and compute the
                       divergence term in the viscous normal stresses. */
                    const su2double lambda     = -TWO3*viscosityLam;
                    const su2double lamDivTerm =  lambda*divVel;

                    /* Compute the viscous stress tensor and the normal flux.
                       Note that there is a plus sign for the heat flux, because
                       the normal points into the geometry. */
                    const su2double tauxx = 2.0*viscosityLam*dudx + lamDivTerm;
                    const su2double tauyy = 2.0*viscosityLam*dvdy + lamDivTerm;
                    const su2double tauzz = 2.0*viscosityLam*dwdz + lamDivTerm;

                    const su2double tauxy = viscosityLam*(dudy + dvdx);
                    const su2double tauxz = viscosityLam*(dudz + dwdx);
                    const su2double tauyz = viscosityLam*(dvdz + dwdy);

                    const su2double qHeatNorm = viscosityLam*factHeatFluxLam
                                              * (dStaticEnergydx*normals[0]
                                              +  dStaticEnergydy*normals[1]
                                              +  dStaticEnergydz*normals[2]);

                    /* Update the viscous force and moment. Note that the normal
                       points into the geometry, hence the minus sign for the stress. */
                    const su2double scaleFac =  weights[i]*normals[nDim]*factor;

                    const su2double fx = -scaleFac*(tauxx*normals[0] + tauxy*normals[1]
                                       +            tauxz*normals[2]);
                    const su2double fy = -scaleFac*(tauxy*normals[0] + tauyy*normals[1]
                                       +            tauyz*normals[2]);
                    const su2double fz = -scaleFac*(tauxz*normals[0] + tauyz*normals[1]
                                       +            tauzz*normals[2]);

                    forceViscous[0] += fx;
                    forceViscous[1] += fy;
                    forceViscous[2] += fz;

                    const su2double dx = coord[0] - origin[0];
                    const su2double dy = coord[1] - origin[1];
                    const su2double dz = coord[2] - origin[2];

                    momentViscous[0] += (fz*dy - fy*dz)/refLength;
                    momentViscous[1] += (fx*dz - fz*dx)/refLength;
                    momentViscous[2] += (fy*dx - fx*dy)/refLength;

                    /* Update the heat flux and maximum heat flux for this marker. */
                    heatVisc[iMarker] += qHeatNorm*weights[i]*normals[nDim]*refHeatFlux;
                    maxHeatFluxVisc[iMarker] = max(maxHeatFluxVisc[iMarker], fabs(qHeatNorm));
                  }
                }

                break;
              }
            }

            /* Update the value of the counter l to the end index of the
               current chunk. */
            l = lEnd;
          }
        }

        /*--- Project forces and store the non-dimensional coefficients ---*/
        if (nDim == 2) {
          cdVisc[iMarker]   =  forceViscous[0]*cos(alpha) + forceViscous[1]*sin(alpha);
          clVisc[iMarker]   = -forceViscous[0]*sin(alpha) + forceViscous[1]*cos(alpha);
          cEffVisc[iMarker] = clVisc[iMarker] / (cdVisc[iMarker]+EPS);
          cMzVisc[iMarker]  = momentViscous[2];
          cFxVisc[iMarker]  = forceViscous[0];
          cFyVisc[iMarker]  = forceViscous[1];
        }
        if (nDim == 3) {
          cdVisc[iMarker]   =  forceViscous[0]*cos(alpha)*cos(beta)
                             +  forceViscous[1]*sin(beta)
                             +  forceViscous[2]*sin(alpha)*cos(beta);
          clVisc[iMarker]   = -forceViscous[0]*sin(alpha) + forceViscous[2]*cos(alpha);
          csfVisc[iMarker]  = -forceViscous[0]*sin(beta)*cos(alpha)
                             +  forceViscous[1]*cos(beta)
                             -  forceViscous[2]*sin(beta)*sin(alpha);
          cEffVisc[iMarker] = clVisc[iMarker]/(cdVisc[iMarker] + EPS);
          cMxVisc[iMarker]  = momentViscous[0];
          cMyVisc[iMarker]  = momentViscous[1];
          cMzVisc[iMarker]  = momentViscous[2];
          cFxVisc[iMarker]  = forceViscous[0];
          cFyVisc[iMarker]  = forceViscous[1];
          cFzVisc[iMarker]  = forceViscous[2];
        }

        allBoundCDVisc   += cdVisc[iMarker];
        allBoundCLVisc   += clVisc[iMarker];
        allBoundCSFVisc  += csfVisc[iMarker];
        allBoundCMxVisc  += cMxVisc[iMarker];
        allBoundCMyVisc  += cMyVisc[iMarker];
        allBoundCMzVisc  += cMzVisc[iMarker];
        allBoundCFxVisc  += cFxVisc[iMarker];
        allBoundCFyVisc  += cFyVisc[iMarker];
        allBoundCFzVisc  += cFzVisc[iMarker];

        allBoundHeatFluxVisc   += heatVisc[iMarker];
        allBoundMaxHeatFluxVisc = max(allBoundMaxHeatFluxVisc,
                                        maxHeatFluxVisc[iMarker]);

        /*--- Compute the coefficients per surface ---*/
        for(unsigned short iMarkerMonitoring=0; iMarkerMonitoring<config->GetnMarkerMonitoring();
                         ++iMarkerMonitoring) {
          string monitoringTag = config->GetMarkerMonitoringTagBound(iMarkerMonitoring);
          string markerTag = config->GetMarkerAllTagBound(iMarker);
          if (markerTag == monitoringTag) {
            surfaceCLVisc[iMarkerMonitoring]   += clVisc[iMarker];
            surfaceCDVisc[iMarkerMonitoring]   += cdVisc[iMarker];
            surfaceCSFVisc[iMarkerMonitoring]  += csfVisc[iMarker];
            surfaceCEffVisc[iMarkerMonitoring] += cEffVisc[iMarker];
            surfaceCFxVisc[iMarkerMonitoring]  += cFxVisc[iMarker];
            surfaceCFyVisc[iMarkerMonitoring]  += cFyVisc[iMarker];
            surfaceCFzVisc[iMarkerMonitoring]  += cFzVisc[iMarker];
            surfaceCMxVisc[iMarkerMonitoring]  += cMxVisc[iMarker];
            surfaceCMyVisc[iMarkerMonitoring]  += cMyVisc[iMarker];
            surfaceCMzVisc[iMarkerMonitoring]  += cMzVisc[iMarker];
          }
        }
      }
    }
  }

#ifdef HAVE_MPI

  /*--- Parallel mode. The data from all ranks must be gathered.
        Determine the size of the communication buffer. ---*/
  const unsigned long nCommSize = 9*config->GetnMarkerMonitoring() + 10;

  /*--- Define the communication buffers and store to local data in
        the local buffer. ---*/
  vector<su2double> locBuf(nCommSize), globBuf(nCommSize);

  unsigned long ii = 0;
  locBuf[ii++] = allBoundCDVisc;  locBuf[ii++] = allBoundCLVisc;
  locBuf[ii++] = allBoundCSFVisc; locBuf[ii++] = allBoundCMxVisc;
  locBuf[ii++] = allBoundCMyVisc; locBuf[ii++] = allBoundCMzVisc;
  locBuf[ii++] = allBoundCFxVisc; locBuf[ii++] = allBoundCFyVisc;
  locBuf[ii++] = allBoundCFzVisc; locBuf[ii++] = allBoundHeatFluxVisc;

  for(unsigned short i=0; i<config->GetnMarkerMonitoring(); ++i) {
    locBuf[ii++] = surfaceCLVisc[i];  locBuf[ii++] = surfaceCDVisc[i];
    locBuf[ii++] = surfaceCSFVisc[i]; locBuf[ii++] = surfaceCFxVisc[i];
    locBuf[ii++] = surfaceCFyVisc[i]; locBuf[ii++] = surfaceCFzVisc[i];
    locBuf[ii++] = surfaceCMxVisc[i]; locBuf[ii++] = surfaceCMyVisc[i];
    locBuf[ii++] = surfaceCMzVisc[i];
  }

  /* Sum up all the data from all ranks. The result will be available on all ranks. */
  if (config->GetCommLevel() == COMM_FULL) {
    SU2_MPI::Allreduce(locBuf.data(), globBuf.data(), nCommSize, MPI_DOUBLE,
                       MPI_SUM, SU2_MPI::GetComm());
  }

  /*--- Copy the data back from globBuf into the required variables. ---*/
  ii = 0;
  allBoundCDVisc  = globBuf[ii++]; allBoundCLVisc       = globBuf[ii++];
  allBoundCSFVisc = globBuf[ii++]; allBoundCMxVisc      = globBuf[ii++];
  allBoundCMyVisc = globBuf[ii++]; allBoundCMzVisc      = globBuf[ii++];
  allBoundCFxVisc = globBuf[ii++]; allBoundCFyVisc      = globBuf[ii++];
  allBoundCFzVisc = globBuf[ii++]; allBoundHeatFluxVisc = globBuf[ii++];

  allBoundCEffVisc = allBoundCLVisc/(allBoundCDVisc + EPS);

  for(unsigned short i=0; i<config->GetnMarkerMonitoring(); ++i) {
    surfaceCLVisc[i]  = globBuf[ii++]; surfaceCDVisc[i]  = globBuf[ii++];
    surfaceCSFVisc[i] = globBuf[ii++]; surfaceCFxVisc[i] = globBuf[ii++];
    surfaceCFyVisc[i] = globBuf[ii++]; surfaceCFzVisc[i] = globBuf[ii++];
    surfaceCMxVisc[i] = globBuf[ii++]; surfaceCMyVisc[i] = globBuf[ii++];
    surfaceCMzVisc[i] = globBuf[ii++];

    surfaceCEffVisc[i] = surfaceCLVisc[i]/(surfaceCDVisc[i] + EPS);
  }

  /* Determine the maximum heat flux over all ranks. */
  su2double localMax = allBoundMaxHeatFluxVisc;
  if (config->GetCommLevel() == COMM_FULL) {
    SU2_MPI::Allreduce(&localMax, &allBoundMaxHeatFluxVisc, 1, MPI_DOUBLE,
                       MPI_MAX, SU2_MPI::GetComm());
  }
#endif

  /*--- Update the total coefficients (note that all the nodes have the same value)---*/
  totalCD   += allBoundCDVisc;
  totalCL   += allBoundCLVisc;
  totalCSF  += allBoundCSFVisc;
  totalCEff  = totalCL / (totalCD + EPS);
  totalCMx  += allBoundCMxVisc;
  totalCMy  += allBoundCMyVisc;
  totalCMz  += allBoundCMzVisc;
  totalCFx  += allBoundCFxVisc;
  totalCFy  += allBoundCFyVisc;
  totalCFz  += allBoundCFzVisc;

  /*--- Update the total coefficients per surface (note that all the nodes have the same value)---*/
  for (unsigned short iMarkerMonitoring=0; iMarkerMonitoring<config->GetnMarkerMonitoring();
                    ++iMarkerMonitoring) {
    surfaceCL[iMarkerMonitoring]   += surfaceCLVisc[iMarkerMonitoring];
    surfaceCD[iMarkerMonitoring]   += surfaceCDVisc[iMarkerMonitoring];
    surfaceCSF[iMarkerMonitoring]  += surfaceCSFVisc[iMarkerMonitoring];
    surfaceCEff[iMarkerMonitoring]  = surfaceCL[iMarkerMonitoring] / (surfaceCD[iMarkerMonitoring] + EPS);
    surfaceCFx[iMarkerMonitoring]  += surfaceCFxVisc[iMarkerMonitoring];
    surfaceCFy[iMarkerMonitoring]  += surfaceCFyVisc[iMarkerMonitoring];
    surfaceCFz[iMarkerMonitoring]  += surfaceCFzVisc[iMarkerMonitoring];
    surfaceCMx[iMarkerMonitoring]  += surfaceCMxVisc[iMarkerMonitoring];
    surfaceCMy[iMarkerMonitoring]  += surfaceCMyVisc[iMarkerMonitoring];
    surfaceCMz[iMarkerMonitoring]  += surfaceCMzVisc[iMarkerMonitoring];
  }
}

void CFEMDGNSSolver::SetTimeStep(CGeometry *geometry, CSolver **solverContainer, CConfig *config,
                                    unsigned short iMesh, unsigned long iteration) {
  SU2_ZONE_SCOPED

  /* Check whether or not a time stepping scheme is used. */
  const bool timeStepping = config->GetTimeMarching() == TimeMarching::TIME_STEPPING;

  /* Allocate the memory for the work array and initialize it to zero to avoid
     warnings in debug mode  about uninitialized memory when padding is applied. */
  vector<su2double> workArrayVec(sizeWorkArray, 0.0);
  su2double *workArray = workArrayVec.data();

  /* Constant factor present in the heat flux vector, namely the ratio of
     thermal conductivity and viscosity. */
  const su2double factHeatFluxLam  = gamma/prandtlLam;
  const su2double factHeatFluxTurb = gamma/prandtlTurb;

  /* Constant ratio of the second viscosity and the viscosity itself. */
  const su2double lambdaOverMu = -TWO3;

  /* The eigenvalues of the viscous Jacobian, scaled by the kinematic viscosity,
     are 1.0, 2.0 + lambdaOverMu and kOverCv/Mu. The last is variable due to the
     possible presence of an eddy viscosity, but the first two are constant and
     the maximum can be determined. */
  const su2double radOverNuTerm = max(1.0, 2.0+lambdaOverMu);

  /* Store the number of metric points per DOF, which depends
     on the number of dimensions. */
  const unsigned short nMetricPerPoint = nDim*nDim + 1;

  /* Determine the number of elements that are treated simultaneously
     in the matrix products to obtain good gemm performance. */
  const unsigned short nPadInput  = config->GetSizeMatMulPadding();
  const unsigned short nElemSimul = nPadInput/nVar;

  /* Determine the minimum padded size in the matrix multiplications, which
     corresponds to 64 byte alignment. */
  const unsigned short nPadMin = 64/sizeof(passivedouble);

  /* Initialize the minimum and maximum time step. */
  minDeltaTime = 1.e25; maxDeltaTime = 0.0;

  /* Easier storage of the cfl number. Note that if we are using explicit
   time stepping, the regular cfl condition has been overwritten with the
   unsteady cfl condition in the config post-processing (if non-zero). */

  const su2double cfl = config->GetCFL(iMesh);

  /*--- Explicit time stepping with imposed time step (eventually will
   allow for local time stepping with this value imposed as the time
   for syncing the cells). If the unsteady cfl is set to zero (default),
   it uses the defined unsteady time step, otherwise it computes the time
   step based on the provided unsteady cfl. Note that the regular cfl
   option in the config is always ignored with time stepping. ---*/
  if (timeStepping && (config->GetUnstCFL() == 0.0)) {

    /*--- Loop over the owned volume elements and set the fixed dt. ---*/
    for(unsigned long l=0; l<nVolElemOwned; ++l)
      vecDeltaTime[l] = config->GetDeltaUnstTimeND();

  } else {

    /*--- Check for a compressible solver. ---*/
    if(config->GetKindRegime() == EnumRegime::COMPRESSIBLE) {

      /*--- Loop over the owned volume elements. Multiple elements are treated
            simultaneously to improve the performance of the matrix
            multiplications. As a consequence, the update of the counter l
            happens at the end of this loop section. ---*/
      for(unsigned long l=0; l<nVolElemOwned;) {

        /* Determine the end index for this chunk of elements and the padded
           N value in the gemm computations. */
        unsigned long lEnd;
        unsigned short ind, llEnd, nPad;

        MetaDataChunkOfElem(volElem, l, nVolElemOwned, nElemSimul, nPadMin,
                            lEnd, ind, llEnd, nPad);

        /* Get the required data from the corresponding standard element. */
        const unsigned short nDOFs          = volElem[l].nDOFsSol;
        const su2double *matDerBasisSolDOFs = standardElementsSol[ind].GetMatDerBasisFunctionsSolDOFs();

        unsigned short nPoly = standardElementsSol[ind].GetNPoly();
        if(nPoly == 0) nPoly = 1;

        /*--- Set the pointers for the local arrays. ---*/
        su2double *solDOFs     = workArray;
        su2double *gradSolDOFs = solDOFs + nDOFs*nPad;

        /* Determine the offset between the r-derivatives and s-derivatives, which is
           also the offset between s- and t-derivatives, of the solution in the DOFs. */
        const unsigned short offDerivSol = nPad*volElem[l].nDOFsSol;

        /*--- Compute the gradients of the conserved variables if a subgrid
              scale model for LES is used. ---*/
        if( sgsModelUsed ) {

          /* Copy the solution of the DOFs into solDOFs for this chunk of elements. */
          for(unsigned short ll=0; ll<llEnd; ++ll) {

            /* Easier storage of the solution of this element. */
            const unsigned long lInd = l + ll;
            const su2double *sol = vecSolDOFs.data() + nVar*volElem[lInd].offsetDOFsSolLocal;

            /* Loop over the DOFs and copy the data. */
            const unsigned short llNVar = ll*nVar;
            for(unsigned short i=0; i<nDOFs; ++i)
              for(unsigned short mm=0; mm<nVar; ++mm)
                solDOFs[i*nPad+llNVar+mm] =  sol[i*nVar+mm];
          }

          /* Call the general function to carry out the matrix product to determine
             the gradients in the DOFs of this chunk of elements. */
          blasFunctions->Gemm(nDOFs*nDim, nPad, nDOFs, matDerBasisSolDOFs, solDOFs, gradSolDOFs, config);
        }

        /*--- Make a distinction between 2D and 3D for optimal performance. ---*/
        switch( nDim ) {

          case 2: {

            /*--- 2D simulation. Loop over the chunk of elements. ---*/
            for(unsigned short ll=0; ll<llEnd; ++ll) {
              const unsigned short llNVar = ll*nVar;
              const unsigned long  lInd   = l + ll;

              /* Compute the length scale of this element and initialize the
                 inviscid and viscous spectral radii to zero. */
              const su2double lenScaleInv = nPoly/volElem[lInd].lenScale;
              const su2double lenScale    = 1.0/lenScaleInv;

              su2double charVel2Max = 0.0, radViscMax = 0.0;

              /* Loop over the DOFs of the element to determine the time step. */
              for(unsigned short i=0; i<nDOFs; ++i) {
                const su2double *solDOF  = vecSolDOFs.data()
                                         + nVar*(volElem[lInd].offsetDOFsSolLocal + i);
                const su2double *gridVel = volElem[lInd].gridVelocitiesSolDOFs.data()
                                         + i*nDim;

                /* Compute the velocities and the internal energy per unit mass. */
                const su2double densityInv   = 1.0/solDOF[0];
                const su2double u            = densityInv*solDOF[1];
                const su2double v            = densityInv*solDOF[2];
                const su2double staticEnergy = densityInv*solDOF[3] - 0.5*(u*u + v*v);

                /*--- Compute the maximum value of the wave speed. This is a rather
                      conservative estimate. ---*/
                fluidModel->SetTDStateRhoe(solDOF[0], staticEnergy);
                const su2double soundSpeed2 = fluidModel->GetSoundSpeed2();
                const su2double soundSpeed  = sqrt(fabs(soundSpeed2));

                const su2double radx     = fabs(u-gridVel[0]) + soundSpeed;
                const su2double rady     = fabs(v-gridVel[1]) + soundSpeed;
                const su2double charVel2 = radx*radx + rady*rady;

                charVel2Max = max(charVel2Max, charVel2);

                /* Compute the laminar kinematic viscosity and check if an eddy
                   viscosity must be determined. */
                const su2double muLam = fluidModel->GetLaminarViscosity();
                su2double muTurb      = 0.0;

                if( sgsModelUsed ) {

                  /* Set the pointers to the locations where the gradients
                     of this DOF start. */
                  const su2double *solDOFDr = gradSolDOFs + i*nPad + llNVar;
                  const su2double *solDOFDs = solDOFDr    + offDerivSol;

                  /* Compute the true value of the metric terms in this DOF. Note that in
                     metricTerms the metric terms scaled by the Jacobian are stored. */
                  const su2double *metricTerms = volElem[lInd].metricTermsSolDOFs.data()
                                               + i*nMetricPerPoint;
                  const su2double jacInv       = 1.0/metricTerms[0];

                  const su2double drdx = jacInv*metricTerms[1];
                  const su2double drdy = jacInv*metricTerms[2];

                  const su2double dsdx = jacInv*metricTerms[3];
                  const su2double dsdy = jacInv*metricTerms[4];

                  /*--- Compute the Cartesian gradients of the independent solution
                        variables from the gradients in parametric coordinates and the metric
                        terms in this DOF. ---*/
                  const su2double drhodx = solDOFDr[0]*drdx + solDOFDs[0]*dsdx;
                  const su2double drudx  = solDOFDr[1]*drdx + solDOFDs[1]*dsdx;
                  const su2double drvdx  = solDOFDr[2]*drdx + solDOFDs[2]*dsdx;

                  const su2double drhody = solDOFDr[0]*drdy + solDOFDs[0]*dsdy;
                  const su2double drudy  = solDOFDr[1]*drdy + solDOFDs[1]*dsdy;
                  const su2double drvdy  = solDOFDr[2]*drdy + solDOFDs[2]*dsdy;

                  /*--- Compute the Cartesian gradients of the velocities. ---*/
                  const su2double dudx = densityInv*(drudx - u*drhodx);
                  const su2double dvdx = densityInv*(drvdx - v*drhodx);
                  const su2double dudy = densityInv*(drudy - u*drhody);
                  const su2double dvdy = densityInv*(drvdy - v*drhody);

                  /* Compute the eddy viscosity. */
                  const su2double dist = volElem[lInd].wallDistanceSolDOFs[i];
                  muTurb = sgsModel->ComputeEddyViscosity2D(solDOF[0], dudx, dudy,
                                                             dvdx, dvdy, lenScale,
                                                             dist);
                }

                /*--- Determine the viscous spectral radius. ---*/
                const su2double mu           = muLam + muTurb;
                const su2double kOverCv      = muLam*factHeatFluxLam
                                             + muTurb*factHeatFluxTurb;
                const su2double factHeatFlux = kOverCv/mu;

                const su2double radVisc = densityInv*mu*max(radOverNuTerm, factHeatFlux);

                /* Update the maximum value of the viscous spectral radius. */
                radViscMax = max(radViscMax, radVisc);
              }

              /*--- Compute the time step for the element and update the minimum and
                    maximum value. Take the factor for time accurate local time
                    stepping into account for the minimum and maximum. ---*/
              const su2double dtInv = lenScaleInv*(sqrt(charVel2Max) + radViscMax*lenScaleInv);

              vecDeltaTime[lInd] = cfl/dtInv;

              const su2double dtEff = volElem[lInd].factTimeLevel*vecDeltaTime[lInd];
              minDeltaTime = min(minDeltaTime, dtEff);
              maxDeltaTime = max(maxDeltaTime, dtEff);
            }

            break;
          }

          /*------------------------------------------------------------------*/

          case 3: {

            /*--- 3D simulation. Loop over the chunk of elements. ---*/
            for(unsigned short ll=0; ll<llEnd; ++ll) {
              const unsigned short llNVar = ll*nVar;
              const unsigned long  lInd   = l + ll;

              /* Compute the length scale of this element and initialize the
                 inviscid and viscous spectral radii to zero. */
              const su2double lenScaleInv = nPoly/volElem[lInd].lenScale;
              const su2double lenScale    = 1.0/lenScaleInv;

              su2double charVel2Max = 0.0, radViscMax = 0.0;

              /* Loop over the DOFs of the element to determine the time step. */
              for(unsigned short i=0; i<nDOFs; ++i) {
                const su2double *solDOF  = vecSolDOFs.data()
                                         + nVar*(volElem[lInd].offsetDOFsSolLocal + i);
                const su2double *gridVel = volElem[lInd].gridVelocitiesSolDOFs.data()
                                         + i*nDim;

                /* Compute the velocities and the internal energy per unit mass. */
                const su2double densityInv   = 1.0/solDOF[0];
                const su2double u            = densityInv*solDOF[1];
                const su2double v            = densityInv*solDOF[2];
                const su2double w            = densityInv*solDOF[3];
                const su2double staticEnergy = densityInv*solDOF[4] - 0.5*(u*u + v*v + w*w);

                /*--- Compute the maximum value of the wave speed. This is a rather
                      conservative estimate. ---*/
                fluidModel->SetTDStateRhoe(solDOF[0], staticEnergy);
                const su2double soundSpeed2 = fluidModel->GetSoundSpeed2();
                const su2double soundSpeed  = sqrt(fabs(soundSpeed2));

                const su2double radx     = fabs(u-gridVel[0]) + soundSpeed;
                const su2double rady     = fabs(v-gridVel[1]) + soundSpeed;
                const su2double radz     = fabs(w-gridVel[2]) + soundSpeed;
                const su2double charVel2 = radx*radx + rady*rady + radz*radz;

                charVel2Max = max(charVel2Max, charVel2);

                /* Compute the laminar kinematic viscosity and check if an eddy
                   viscosity must be determined. */
                const su2double muLam = fluidModel->GetLaminarViscosity();
                su2double muTurb      = 0.0;

                if( sgsModelUsed ) {

                  /* Set the pointers to the locations where the gradients
                     of this DOF start. */
                  const su2double *solDOFDr = gradSolDOFs + i*nPad + llNVar;
                  const su2double *solDOFDs = solDOFDr    + offDerivSol;
                  const su2double *solDOFDt = solDOFDs    + offDerivSol;

                  /* Compute the true value of the metric terms in this DOF. Note that in
                     metricTerms the metric terms scaled by the Jacobian are stored. */
                  const su2double *metricTerms = volElem[lInd].metricTermsSolDOFs.data()
                                               + i*nMetricPerPoint;
                  const su2double jacInv       = 1.0/metricTerms[0];

                  const su2double drdx = jacInv*metricTerms[1];
                  const su2double drdy = jacInv*metricTerms[2];
                  const su2double drdz = jacInv*metricTerms[3];

                  const su2double dsdx = jacInv*metricTerms[4];
                  const su2double dsdy = jacInv*metricTerms[5];
                  const su2double dsdz = jacInv*metricTerms[6];

                  const su2double dtdx = jacInv*metricTerms[7];
                  const su2double dtdy = jacInv*metricTerms[8];
                  const su2double dtdz = jacInv*metricTerms[9];

                  /*--- Compute the Cartesian gradients of the independent solution
                        variables from the gradients in parametric coordinates and the metric
                        terms in this DOF. ---*/
                  const su2double drhodx = solDOFDr[0]*drdx + solDOFDs[0]*dsdx + solDOFDt[0]*dtdx;
                  const su2double drux   = solDOFDr[1]*drdx + solDOFDs[1]*dsdx + solDOFDt[1]*dtdx;
                  const su2double drvx   = solDOFDr[2]*drdx + solDOFDs[2]*dsdx + solDOFDt[2]*dtdx;
                  const su2double drwx   = solDOFDr[3]*drdx + solDOFDs[3]*dsdx + solDOFDt[3]*dtdx;

                  const su2double drhody = solDOFDr[0]*drdy + solDOFDs[0]*dsdy + solDOFDt[0]*dtdy;
                  const su2double druy   = solDOFDr[1]*drdy + solDOFDs[1]*dsdy + solDOFDt[1]*dtdy;
                  const su2double drvy   = solDOFDr[2]*drdy + solDOFDs[2]*dsdy + solDOFDt[2]*dtdy;
                  const su2double drwy   = solDOFDr[3]*drdy + solDOFDs[3]*dsdy + solDOFDt[3]*dtdy;

                  const su2double drhodz = solDOFDr[0]*drdz + solDOFDs[0]*dsdz + solDOFDt[0]*dtdz;
                  const su2double druz   = solDOFDr[1]*drdz + solDOFDs[1]*dsdz + solDOFDt[1]*dtdz;
                  const su2double drvz   = solDOFDr[2]*drdz + solDOFDs[2]*dsdz + solDOFDt[2]*dtdz;
                  const su2double drwz   = solDOFDr[3]*drdz + solDOFDs[3]*dsdz + solDOFDt[3]*dtdz;

                  /*--- Compute the Cartesian gradients of the velocities. ---*/
                  const su2double dudx = densityInv*(drux - u*drhodx);
                  const su2double dudy = densityInv*(druy - u*drhody);
                  const su2double dudz = densityInv*(druz - u*drhodz);

                  const su2double dvdx = densityInv*(drvx - v*drhodx);
                  const su2double dvdy = densityInv*(drvy - v*drhody);
                  const su2double dvdz = densityInv*(drvz - v*drhodz);

                  const su2double dwdx = densityInv*(drwx - w*drhodx);
                  const su2double dwdy = densityInv*(drwy - w*drhody);
                  const su2double dwdz = densityInv*(drwz - w*drhodz);

                  /* Compute the eddy viscosity. */
                  const su2double dist = volElem[lInd].wallDistanceSolDOFs[i];
                  muTurb = sgsModel->ComputeEddyViscosity3D(solDOF[0], dudx, dudy, dudz,
                                                             dvdx, dvdy, dvdz, dwdx, dwdy,
                                                             dwdz, lenScale, dist);
                }

                /*--- Determine the viscous spectral radius. ---*/
                const su2double mu           = muLam + muTurb;
                const su2double kOverCv      = muLam*factHeatFluxLam
                                             + muTurb*factHeatFluxTurb;
                const su2double factHeatFlux = kOverCv/mu;

                const su2double radVisc = densityInv*mu*max(radOverNuTerm, factHeatFlux);

                /* Update the maximum value of the viscous spectral radius. */
                radViscMax = max(radViscMax, radVisc);
              }

              /*--- Compute the time step for the element and update the minimum and
                    maximum value. Take the factor for time accurate local time
                    stepping into account for the minimum and maximum. ---*/
              const su2double dtInv = lenScaleInv*(sqrt(charVel2Max) + radViscMax*lenScaleInv);

              vecDeltaTime[lInd] = cfl/dtInv;

              const su2double dtEff = volElem[lInd].factTimeLevel*vecDeltaTime[lInd];
              minDeltaTime = min(minDeltaTime, dtEff);
              maxDeltaTime = max(maxDeltaTime, dtEff);
            }

            break;
          }
        }

        /* Update the value of the counter l to the end index of the
           current chunk. */
        l = lEnd;
      }
    }
    else {

      /*--- Incompressible solver. ---*/

      SU2_MPI::Error("Incompressible solver not implemented yet", CURRENT_FUNCTION);
    }

    /*--- Compute the max and the min dt (in parallel). Note that we only
     do this for steady calculations if the high verbosity is set, but we
     always perform the reduction for unsteady calculations where the cfl
     limit is used to set the global time step. ---*/
    if ((config->GetCommLevel() == COMM_FULL) || timeStepping) {
#ifdef HAVE_MPI
      su2double rbufTime = minDeltaTime;
      SU2_MPI::Allreduce(&rbufTime, &minDeltaTime, 1, MPI_DOUBLE, MPI_MIN, SU2_MPI::GetComm());

      rbufTime = maxDeltaTime;
      SU2_MPI::Allreduce(&rbufTime, &maxDeltaTime, 1, MPI_DOUBLE, MPI_MAX, SU2_MPI::GetComm());
#endif
    }

    /*--- For explicit time stepping with an unsteady cfl imposed, use the
          minimum delta time of the entire mesh. As Min_Delta_Time is scaled to
          the time step of the largest time level, a correction must be used
          for the time level when time accurate local time stepping is used. ---*/
    if (timeStepping) {
      for(unsigned long l=0; l<nVolElemOwned; ++l)
        vecDeltaTime[l] = minDeltaTime/volElem[l].factTimeLevel;

      config->SetDeltaUnstTimeND(minDeltaTime);
    }
  }
}

void CFEMDGNSSolver::ADERDGAliasedPredictorResidual2D(CConfig              *config,
                                                           CVolumeElementFEM    *elem,
                                                           const su2double      *sol,
                                                           const unsigned short nSimul,
                                                           const unsigned short nPad,
                                                           su2double            *res,
                                                           su2double            *work) {
  SU2_ZONE_SCOPED
  /* Constant factor present in the heat flux vector. */
  const su2double factHeatFluxLam  = gamma/prandtlLam;
  const su2double factHeatFluxTurb = gamma/prandtlTurb;

  /* Get the necessary information from the standard element. */
  const unsigned short ind                = elem->indStandardElement;
  const unsigned short nInt               = standardElementsSol[ind].GetNIntegration();
  const unsigned short nDOFs              = elem->nDOFsSol;
  const su2double *matBasisInt            = standardElementsSol[ind].GetMatBasisFunctionsIntegration();
  const su2double *matDerBasisInt         = matBasisInt + nDOFs*nInt;
  const su2double *matDerBasisSolDOFs     = standardElementsSol[ind].GetMatDerBasisFunctionsSolDOFs();
  const su2double *basisFunctionsIntTrans = standardElementsSol[ind].GetBasisFunctionsIntegrationTrans();
  const su2double *weights                = standardElementsSol[ind].GetWeightsIntegration();

  unsigned short nPoly = standardElementsSol[ind].GetNPoly();
  if(nPoly == 0) nPoly = 1;

  /* Compute the length scale of the current element for the LES. */
  const su2double lenScale = elem->lenScale/nPoly;

  /* Set the pointers for fluxes in the DOFs, the gradient of the fluxes in
     the integration points, the gradient of the solution in the DOFs and the
     divergence of the fluxes in the integration points. Note that some pointers
     point to the same physical location. This is because this memory can be
     used for different purposes. */
  su2double *fluxXDOF     = work;
  su2double *fluxYDOF     = fluxXDOF + nPad*nDOFs;
  su2double *gradFluxXInt = fluxYDOF + nPad*nDOFs;
  su2double *gradFluxYInt = gradFluxXInt + nDim*nPad*nInt;
  su2double *gradSolDOFs  = gradFluxXInt;
  su2double *divFlux      = work;

  /* Determine the offset between the r-derivatives and s-derivatives of the
     fluxes in the integration points and the offset between the r-derivatives
     and s-derivatives of the solution in the DOFs. */
  const unsigned short offDerivSol    = nPad*nDOFs;
  const unsigned short offDerivFluxes = nPad*nInt;

  /* Store the number of metric points per integration point for readability. */
  const unsigned short nMetricPerPoint = 5;  /* nDim*nDim + 1. */

  /*--------------------------------------------------------------------------*/
  /*---          Construct the Cartesian fluxes in the DOFs.               ---*/
  /*--------------------------------------------------------------------------*/

  /* Compute the derivatives of the solution variables w.r.t. the parametric
     coordinates in the DOFs. */
  blasFunctions->Gemm(nDOFs*nDim, nPad, nDOFs, matDerBasisSolDOFs, sol, gradSolDOFs, config);

  /*--- Loop over the number of entities that are treated simultaneously. */
  for(unsigned short simul=0; simul<nSimul; ++simul) {

    /*--- Loop over the DOFs to compute the Cartesian fluxes in the DOFs. ---*/
    for(unsigned short i=0; i<nDOFs; ++i) {

      /* Set the pointers for the solution, its gradients and the fluxes
         for this DOF. */
      const unsigned short offDOF = i*nPad + simul*nVar;
      const su2double *solDOF     = sol         + offDOF;
      const su2double *solDOFDr   = gradSolDOFs + offDOF;
      const su2double *solDOFDs   = solDOFDr    + offDerivSol;
      su2double *fluxX            = fluxXDOF    + offDOF;
      su2double *fluxY            = fluxYDOF    + offDOF;

      /* Set the pointer to the grid velocities at the location of the
         solution DOFS. THIS IS A TEMPORARY IMPLEMENTATION. WHEN AN ACTUAL
         MOTION IS SPECIFIED, THE DATA FOR THIS DOF FOR THE CURRENT TIME
         INTEGRATION POINT MUST BE TAKEN. */
      const su2double *gridVel = elem->gridVelocitiesSolDOFs.data() + 2*i; /* nDim*i. */

      /* Compute the true value of the metric terms in this DOF. Note that in
         metricTerms the metric terms scaled by the Jacobian are stored. THIS
         IS A TEMPORARY IMPLEMENTATION. WHEN AN ACTUAL MOTION IS SPECIFIED, THE
         DATA FOR THIS DOF FOR THE CURRENT TIME INTEGRATION POINT MUST BE TAKEN. */
      const su2double *metricTerms = elem->metricTermsSolDOFs.data()
                                   + i*nMetricPerPoint;
      const su2double jacInv       = 1.0/metricTerms[0];

      const su2double drdx = jacInv*metricTerms[1];
      const su2double drdy = jacInv*metricTerms[2];

      const su2double dsdx = jacInv*metricTerms[3];
      const su2double dsdy = jacInv*metricTerms[4];

      /* Compute the Cartesian gradients of the independent solution variables
         from the gradients in parametric coordinates and the metric terms. */
      const su2double drhodx = solDOFDr[0]*drdx + solDOFDs[0]*dsdx;
      const su2double drudx  = solDOFDr[1]*drdx + solDOFDs[1]*dsdx;
      const su2double drvdx  = solDOFDr[2]*drdx + solDOFDs[2]*dsdx;
      const su2double drEdx  = solDOFDr[3]*drdx + solDOFDs[3]*dsdx;

      const su2double drhody = solDOFDr[0]*drdy + solDOFDs[0]*dsdy;
      const su2double drudy  = solDOFDr[1]*drdy + solDOFDs[1]*dsdy;
      const su2double drvdy  = solDOFDr[2]*drdy + solDOFDs[2]*dsdy;
      const su2double drEdy  = solDOFDr[3]*drdy + solDOFDs[3]*dsdy;

      /* Compute the velocities, pressure and laminar viscosity in this DOF. */
      const su2double densityInv   = 1.0/solDOF[0];
      const su2double u            = densityInv*solDOF[1];
      const su2double v            = densityInv*solDOF[2];
      const su2double totalEnergy  = densityInv*solDOF[3];
      const su2double staticEnergy = totalEnergy - 0.5*(u*u + v*v);

      fluidModel->SetTDStateRhoe(solDOF[0], staticEnergy);
      const su2double pressure     = fluidModel->GetPressure();
      const su2double viscosityLam = fluidModel->GetLaminarViscosity();

      /* Compute the Cartesian gradients of the velocities and static energy. */
      const su2double dudx = densityInv*(drudx - u*drhodx);
      const su2double dvdx = densityInv*(drvdx - v*drhodx);
      const su2double dudy = densityInv*(drudy - u*drhody);
      const su2double dvdy = densityInv*(drvdy - v*drhody);

      const su2double dedx = densityInv*(drEdx - totalEnergy*drhodx) - u*dudx - v*dvdx;
      const su2double dedy = densityInv*(drEdy - totalEnergy*drhody) - u*dudy - v*dvdy;

      /* Compute the eddy viscosity, if needed, and the total viscosity. */
      su2double viscosityTurb = 0.0;
      if( sgsModelUsed )
        viscosityTurb = sgsModel->ComputeEddyViscosity2D(solDOF[0], dudx, dudy,
                                                          dvdx, dvdy, lenScale,
                                                          elem->wallDistanceSolDOFs[i]);
      const su2double viscosity = viscosityLam + viscosityTurb;

      /* Compute the total thermal conductivity divided by Cv. */
      const su2double kOverCv = viscosityLam *factHeatFluxLam
                              + viscosityTurb*factHeatFluxTurb;

      /* Set the value of the second viscosity and compute the divergence
         term in the viscous normal stresses. */
      const su2double lambda     = -TWO3*viscosity;
      const su2double lamDivTerm =  lambda*(dudx + dvdy);

      /* Compute the viscous stress tensor. */
      const su2double tauxx = 2.0*viscosity*dudx + lamDivTerm;
      const su2double tauyy = 2.0*viscosity*dvdy + lamDivTerm;
      const su2double tauxy = viscosity*(dudy + dvdx);

      /* The Cartesian fluxes in the x-direction. */
      const su2double uRel = u - gridVel[0];
      fluxX[0] = solDOF[0]*uRel;
      fluxX[1] = solDOF[1]*uRel + pressure - tauxx;
      fluxX[2] = solDOF[2]*uRel - tauxy;
      fluxX[3] = solDOF[3]*uRel + pressure*u - kOverCv*dedx - u*tauxx - v*tauxy;;

      /* The Cartesian fluxes in the y-direction. */
      const su2double vRel = v - gridVel[1];
      fluxY[0] = solDOF[0]*vRel;
      fluxY[1] = solDOF[1]*vRel - tauxy;
      fluxY[2] = solDOF[2]*vRel + pressure - tauyy;
      fluxY[3] = solDOF[3]*vRel + pressure*v - kOverCv*dedy - u*tauxy - v*tauyy;
    }
  }

  /*--------------------------------------------------------------------------*/
  /*--- Compute the derivatives of the Cartesian fluxes w.r.t. the         ---*/
  /*--- parametric coordinates in the integration points.                  ---*/
  /*--------------------------------------------------------------------------*/

  blasFunctions->Gemm(nInt*nDim, nPad, nDOFs, matDerBasisInt, fluxXDOF, gradFluxXInt, config);
  blasFunctions->Gemm(nInt*nDim, nPad, nDOFs, matDerBasisInt, fluxYDOF, gradFluxYInt, config);

  /*--------------------------------------------------------------------------*/
  /*--- Compute the divergence of the fluxes in the integration points,    ---*/
  /*--- multiplied by the integration weight.                              ---*/
  /*--------------------------------------------------------------------------*/

  /*--- Loop over the number of entities that are treated simultaneously. */
  for(unsigned short simul=0; simul<nSimul; ++simul) {

    /*--- Loop over the integration points of the element. ---*/
    for(unsigned short i=0; i<nInt; ++i) {

      /* Set the pointers for this integration point. */
      const unsigned short offInt  = i*nPad + simul*nVar;
      const su2double *gradFluxXDr = gradFluxXInt + offInt;
      const su2double *gradFluxXDs = gradFluxXDr  + offDerivFluxes;
      const su2double *gradFluxYDr = gradFluxYInt + offInt;
      const su2double *gradFluxYDs = gradFluxYDr  + offDerivFluxes;
      su2double       *divFluxInt  = divFlux      + offInt;

      /* Easier storage of the metric terms in this integration point.
         THIS IS A TEMPORARY IMPLEMENTATION. WHEN AN ACTUAL MOTION IS SPECIFIED,
         THE DATA FOR THIS DOF FOR THE CURRENT TIME INTEGRATION POINT MUST
         BE TAKEN. */
      const su2double *metricTerms = elem->metricTerms.data() + i*nMetricPerPoint;

      /* Compute the metric terms multiplied by the integration weight. Note that the
         first term in the metric terms is the Jacobian. */
      const su2double wDrdx = weights[i]*metricTerms[1];
      const su2double wDrdy = weights[i]*metricTerms[2];

      const su2double wDsdx = weights[i]*metricTerms[3];
      const su2double wDsdy = weights[i]*metricTerms[4];

      /* Compute the divergence of the fluxes, multiplied by the
         integration weight. */
      divFluxInt[0] = gradFluxXDr[0]*wDrdx + gradFluxXDs[0]*wDsdx
                    + gradFluxYDr[0]*wDrdy + gradFluxYDs[0]*wDsdy;
      divFluxInt[1] = gradFluxXDr[1]*wDrdx + gradFluxXDs[1]*wDsdx
                    + gradFluxYDr[1]*wDrdy + gradFluxYDs[1]*wDsdy;
      divFluxInt[2] = gradFluxXDr[2]*wDrdx + gradFluxXDs[2]*wDsdx
                    + gradFluxYDr[2]*wDrdy + gradFluxYDs[2]*wDsdy;
      divFluxInt[3] = gradFluxXDr[3]*wDrdx + gradFluxXDs[3]*wDsdx
                    + gradFluxYDr[3]*wDrdy + gradFluxYDs[3]*wDsdy;
    }
  }

  /*--------------------------------------------------------------------------*/
  /*--- Add the body force to the divergence of the fluxes, if such a      ---*/
  /*--- force is present.                                                  ---*/
  /*--------------------------------------------------------------------------*/

  if( config->GetBodyForce() ) {

    /* Easier storage of the body force. */
    const su2double *bodyForceVector = config->GetBodyForceVector();

    /* Compute the solution in the integration points of the element.
       Use gradFluxYInt to store this solution. */
    su2double *solInt = gradFluxYInt;

    blasFunctions->Gemm(nInt, nPad, nDOFs, matBasisInt, sol, solInt, config);

    /*--- Loop over the number of entities that are treated simultaneously. */
    for(unsigned short simul=0; simul<nSimul; ++simul) {

      /*--- Loop over the integration points of the element. ---*/
      for(unsigned short i=0; i<nInt; ++i) {

        /* Set the pointers for this integration point. */
        const unsigned short offInt = i*nPad + simul*nVar;
        const su2double *solThisInt = solInt  + offInt;
        su2double       *divFluxInt = divFlux + offInt;

        /* Easier storage of the metric terms in this integration point.
           THIS IS A TEMPORARY IMPLEMENTATION. WHEN AN ACTUAL MOTION IS SPECIFIED,
           THE DATA FOR THIS DOF FOR THE CURRENT TIME INTEGRATION POINT MUST
           BE TAKEN. */
        const su2double *metricTerms = elem->metricTerms.data() + i*nMetricPerPoint;

        /* Compute the velocities. */
        const su2double rhoInv = 1.0/solThisInt[0];
        const su2double u      = solThisInt[1]*rhoInv;
        const su2double v      = solThisInt[2]*rhoInv;

        /* Add the body force to the flux divergence for the momentum and energy
           equation. Note that the source terms are multiplied with minus the
           integration weight in order to be consistent with the formulation of
           the residual. Also note that for the energy source term the absolute
           velocity must be taken and not the relative. */
        const su2double weightJac = weights[i]*metricTerms[0];

        divFluxInt[1] -= weightJac*bodyForceVector[0];
        divFluxInt[2] -= weightJac*bodyForceVector[1];
        divFluxInt[3] -= weightJac*(u*bodyForceVector[0] + v*bodyForceVector[1]);
      }
    }
  }

  /*--------------------------------------------------------------------------*/
  /*--- Add the source terms of the manufactured solution to the divergence---*/
  /*--- of the fluxes, if a manufactured solution is used.                 ---*/
  /*--------------------------------------------------------------------------*/

  if( verificationSolution ) {
    if( verificationSolution->IsManufacturedSolution() ) {

      /*--- Loop over the number of entities that are treated simultaneously. */
      for(unsigned short simul=0; simul<nSimul; ++simul) {

        /*--- Loop over the integration points of the element. ---*/
        for(unsigned short i=0; i<nInt; ++i) {

          /* Set the pointers for this integration point. */
          const unsigned short offInt  = i*nPad + simul*nVar;
          su2double       *divFluxInt = divFlux + offInt;

          /* Set the pointer to the coordinates in this integration point.
             THIS IS A TEMPORARY IMPLEMENTATION. WHEN AN ACTUAL MOTION IS SPECIFIED,
             THE DATA FOR THIS DOF FOR THE CURRENT TIME INTEGRATION POINT MUST
             BE TAKEN. */
          const su2double *coor = elem->coorIntegrationPoints.data() + i*nDim;

          /* Easier storage of the metric terms in this integration point.
             THIS IS A TEMPORARY IMPLEMENTATION. WHEN AN ACTUAL MOTION IS SPECIFIED,
             THE DATA FOR THIS DOF FOR THE CURRENT TIME INTEGRATION POINT MUST
             BE TAKEN. */
          const su2double *metricTerms = elem->metricTerms.data() + i*nMetricPerPoint;
          const su2double weightJac    = weights[i]*metricTerms[0];

          /* Compute the source terms of the manufactured solution.
             THIS IS A TEMPORARY IMPLEMENTATION. FOR AN ACTUAL TIME ACCURATE
             SIMULATION THE CORRECT TIME MUST BE GIVEN TO THIS FUNCTION. */
          su2double sourceMan[4];
          verificationSolution->GetMMSSourceTerm(coor, 0.0, sourceMan);

          /* Add the source terms to the flux divergence. Note that the source
             terms are multiplied with minus the integration weight in order
             to be consistent with the formulation of the residual. */
          divFluxInt[0] -= weightJac*sourceMan[0];
          divFluxInt[1] -= weightJac*sourceMan[1];
          divFluxInt[2] -= weightJac*sourceMan[2];
          divFluxInt[3] -= weightJac*sourceMan[3];
        }
      }
    }
  }

  /*--------------------------------------------------------------------------*/
  /*--- Compute the residual in the DOFs, which is the matrix product of   ---*/
  /*--- basisFunctionsIntTrans and divFlux.                                ---*/
  /*--------------------------------------------------------------------------*/

  blasFunctions->Gemm(nDOFs, nPad, nInt, basisFunctionsIntTrans, divFlux, res, config);
}

void CFEMDGNSSolver::ADERDGAliasedPredictorResidual3D(CConfig              *config,
                                                           CVolumeElementFEM    *elem,
                                                           const su2double      *sol,
                                                           const unsigned short nSimul,
                                                           const unsigned short nPad,
                                                           su2double            *res,
                                                           su2double            *work) {
  SU2_ZONE_SCOPED
  /* Constant factor present in the heat flux vector. */
  const su2double factHeatFluxLam  = gamma/prandtlLam;
  const su2double factHeatFluxTurb = gamma/prandtlTurb;

  /*--- Get the necessary information from the standard element. ---*/
  const unsigned short ind                = elem->indStandardElement;
  const unsigned short nInt               = standardElementsSol[ind].GetNIntegration();
  const unsigned short nDOFs              = elem->nDOFsSol;
  const su2double *matBasisInt            = standardElementsSol[ind].GetMatBasisFunctionsIntegration();
  const su2double *matDerBasisInt         = matBasisInt + nDOFs*nInt;
  const su2double *matDerBasisSolDOFs     = standardElementsSol[ind].GetMatDerBasisFunctionsSolDOFs();
  const su2double *basisFunctionsIntTrans = standardElementsSol[ind].GetBasisFunctionsIntegrationTrans();
  const su2double *weights                = standardElementsSol[ind].GetWeightsIntegration();

  unsigned short nPoly = standardElementsSol[ind].GetNPoly();
  if(nPoly == 0) nPoly = 1;

  /* Compute the length scale of the current element for the LES. */
  const su2double lenScale = elem->lenScale/nPoly;

  /* Set the pointers for fluxes in the DOFs, the gradient of the fluxes in
     the integration points, the gradient of the solution in the DOFs and the
     divergence of the fluxes in the integration points. Note that some pointers
     point to the same physical location. This is because this memory can be
     used for different purposes. */
  su2double *fluxXDOF     = work;
  su2double *fluxYDOF     = fluxXDOF + nPad*nDOFs;
  su2double *fluxZDOF     = fluxYDOF + nPad*nDOFs;
  su2double *gradFluxXInt = fluxZDOF + nPad*nDOFs;
  su2double *gradFluxYInt = gradFluxXInt + nDim*nPad*nInt;
  su2double *gradFluxZInt = gradFluxYInt + nDim*nPad*nInt;
  su2double *gradSolDOFs  = gradFluxXInt;
  su2double *divFlux      = work;

  /* Determine the offset between the r-derivatives and s-derivatives of the
     fluxes in the integration points and the offset between the r-derivatives
     and s-derivatives of the solution in the DOFs. */
  const unsigned short offDerivSol    = nPad*nDOFs;
  const unsigned short offDerivFluxes = nPad*nInt;

  /* Store the number of metric points per integration point/DOF for readability. */
  const unsigned short nMetricPerPoint = 10;  /* nDim*nDim + 1. */

  /*--------------------------------------------------------------------------*/
  /*---          Construct the Cartesian fluxes in the DOFs.               ---*/
  /*--------------------------------------------------------------------------*/

  /* Compute the derivatives of the solution variables w.r.t. the parametric
     coordinates in the DOFs. */
  blasFunctions->Gemm(nDOFs*nDim, nPad, nDOFs, matDerBasisSolDOFs, sol, gradSolDOFs, config);

  /*--- Loop over the number of entities that are treated simultaneously. */
  for(unsigned short simul=0; simul<nSimul; ++simul) {

    /*--- Loop over the DOFs to compute the Cartesian fluxes in the DOFs. ---*/
    for(unsigned short i=0; i<nDOFs; ++i) {

      /* Set the pointers for the solution, its gradients and the fluxes
         for this DOF. */
      const unsigned short offDOF = i*nPad + simul*nVar;
      const su2double *solDOF     = sol         + offDOF;
      const su2double *solDOFDr   = gradSolDOFs + offDOF;
      const su2double *solDOFDs   = solDOFDr    + offDerivSol;
      const su2double *solDOFDt   = solDOFDs    + offDerivSol;
      su2double *fluxX            = fluxXDOF    + offDOF;
      su2double *fluxY            = fluxYDOF    + offDOF;
      su2double *fluxZ            = fluxZDOF    + offDOF;

      /* Set the pointer to the grid velocities at the location of the
         solution DOFS. THIS IS A TEMPORARY IMPLEMENTATION. WHEN AN ACTUAL
         MOTION IS SPECIFIED, THE DATA FOR THIS DOF FOR THE CURRENT TIME
         INTEGRATION POINT MUST BE TAKEN. */
      const su2double *gridVel = elem->gridVelocitiesSolDOFs.data() + 3*i; /* nDim*i. */

      /* Compute the true value of the metric terms in this DOF. Note that in
         metricTerms the metric terms scaled by the Jacobian are stored. THIS
         IS A TEMPORARY IMPLEMENTATION. WHEN AN ACTUAL MOTION IS SPECIFIED, THE
         DATA FOR THIS DOF FOR THE CURRENT TIME INTEGRATION POINT MUST BE TAKEN. */
      const su2double *metricTerms = elem->metricTermsSolDOFs.data()
                                   + i*nMetricPerPoint;
      const su2double jacInv       = 1.0/metricTerms[0];

      const su2double drdx = jacInv*metricTerms[1];
      const su2double drdy = jacInv*metricTerms[2];
      const su2double drdz = jacInv*metricTerms[3];

      const su2double dsdx = jacInv*metricTerms[4];
      const su2double dsdy = jacInv*metricTerms[5];
      const su2double dsdz = jacInv*metricTerms[6];

      const su2double dtdx = jacInv*metricTerms[7];
      const su2double dtdy = jacInv*metricTerms[8];
      const su2double dtdz = jacInv*metricTerms[9];

      /* Compute the Cartesian gradients of the independent solution variables
         from the gradients in parametric coordinates and the metric terms. */
      const su2double drhodx = solDOFDr[0]*drdx + solDOFDs[0]*dsdx + solDOFDt[0]*dtdx;
      const su2double drudx  = solDOFDr[1]*drdx + solDOFDs[1]*dsdx + solDOFDt[1]*dtdx;
      const su2double drvdx  = solDOFDr[2]*drdx + solDOFDs[2]*dsdx + solDOFDt[2]*dtdx;
      const su2double drwdx  = solDOFDr[3]*drdx + solDOFDs[3]*dsdx + solDOFDt[3]*dtdx;
      const su2double drEdx  = solDOFDr[4]*drdx + solDOFDs[4]*dsdx + solDOFDt[4]*dtdx;

      const su2double drhody = solDOFDr[0]*drdy + solDOFDs[0]*dsdy + solDOFDt[0]*dtdy;
      const su2double drudy  = solDOFDr[1]*drdy + solDOFDs[1]*dsdy + solDOFDt[1]*dtdy;
      const su2double drvdy  = solDOFDr[2]*drdy + solDOFDs[2]*dsdy + solDOFDt[2]*dtdy;
      const su2double drwdy  = solDOFDr[3]*drdy + solDOFDs[3]*dsdy + solDOFDt[3]*dtdy;
      const su2double drEdy  = solDOFDr[4]*drdy + solDOFDs[4]*dsdy + solDOFDt[4]*dtdy;

      const su2double drhodz = solDOFDr[0]*drdz + solDOFDs[0]*dsdz + solDOFDt[0]*dtdz;
      const su2double drudz  = solDOFDr[1]*drdz + solDOFDs[1]*dsdz + solDOFDt[1]*dtdz;
      const su2double drvdz  = solDOFDr[2]*drdz + solDOFDs[2]*dsdz + solDOFDt[2]*dtdz;
      const su2double drwdz  = solDOFDr[3]*drdz + solDOFDs[3]*dsdz + solDOFDt[3]*dtdz;
      const su2double drEdz  = solDOFDr[4]*drdz + solDOFDs[4]*dsdz + solDOFDt[4]*dtdz;

      /* Compute the velocities, pressure and laminar viscosity in this DOF. */
      const su2double densityInv   = 1.0/solDOF[0];
      const su2double u            = densityInv*solDOF[1];
      const su2double v            = densityInv*solDOF[2];
      const su2double w            = densityInv*solDOF[3];
      const su2double totalEnergy  = densityInv*solDOF[4];
      const su2double staticEnergy = totalEnergy - 0.5*(u*u + v*v + w*w);

      fluidModel->SetTDStateRhoe(solDOF[0], staticEnergy);
      const su2double pressure     = fluidModel->GetPressure();
      const su2double viscosityLam = fluidModel->GetLaminarViscosity();

      /* Compute the Cartesian gradients of the velocities and static energy. */
      const su2double dudx = densityInv*(drudx - u*drhodx);
      const su2double dudy = densityInv*(drudy - u*drhody);
      const su2double dudz = densityInv*(drudz - u*drhodz);

      const su2double dvdx = densityInv*(drvdx - v*drhodx);
      const su2double dvdy = densityInv*(drvdy - v*drhody);
      const su2double dvdz = densityInv*(drvdz - v*drhodz);

      const su2double dwdx = densityInv*(drwdx - w*drhodx);
      const su2double dwdy = densityInv*(drwdy - w*drhody);
      const su2double dwdz = densityInv*(drwdz - w*drhodz);

      const su2double dedx = densityInv*(drEdx - totalEnergy*drhodx) - u*dudx - v*dvdx - w*dwdx;
      const su2double dedy = densityInv*(drEdy - totalEnergy*drhody) - u*dudy - v*dvdy - w*dwdy;
      const su2double dedz = densityInv*(drEdz - totalEnergy*drhodz) - u*dudz - v*dvdz - w*dwdz;

      /* Compute the eddy viscosity, if needed, and the total viscosity. */
      su2double viscosityTurb = 0.0;
      if( sgsModelUsed )
        viscosityTurb = sgsModel->ComputeEddyViscosity3D(solDOF[0], dudx, dudy, dudz,
                                                          dvdx, dvdy, dvdz, dwdx,
                                                          dwdy, dwdz, lenScale,
                                                          elem->wallDistanceSolDOFs[i]);
      const su2double viscosity = viscosityLam + viscosityTurb;

      /* Compute the total thermal conductivity divided by Cv. */
      const su2double kOverCv = viscosityLam *factHeatFluxLam
                              + viscosityTurb*factHeatFluxTurb;

      /* Set the value of the second viscosity and compute the divergence
         term in the viscous normal stresses. */
      const su2double lambda     = -TWO3*viscosity;
      const su2double lamDivTerm =  lambda*(dudx + dvdy + dwdz);

      /* Compute the viscous stress tensor. */
      const su2double tauxx = 2.0*viscosity*dudx + lamDivTerm;
      const su2double tauyy = 2.0*viscosity*dvdy + lamDivTerm;
      const su2double tauzz = 2.0*viscosity*dwdz + lamDivTerm;

      const su2double tauxy = viscosity*(dudy + dvdx);
      const su2double tauxz = viscosity*(dudz + dwdx);
      const su2double tauyz = viscosity*(dvdz + dwdy);

      /* The Cartesian fluxes in the x-direction. */
      const su2double uRel = u - gridVel[0];
      fluxX[0] = solDOF[0]*uRel;
      fluxX[1] = solDOF[1]*uRel + pressure - tauxx;
      fluxX[2] = solDOF[2]*uRel - tauxy;
      fluxX[3] = solDOF[3]*uRel - tauxz;
      fluxX[4] = solDOF[4]*uRel + pressure*u - kOverCv*dedx - u*tauxx - v*tauxy - w*tauxz;

      /* The Cartesian fluxes in the y-direction. */
      const su2double vRel = v - gridVel[1];
      fluxY[0] = solDOF[0]*vRel;
      fluxY[1] = solDOF[1]*vRel - tauxy;
      fluxY[2] = solDOF[2]*vRel + pressure - tauyy;
      fluxY[3] = solDOF[3]*vRel - tauyz;
      fluxY[4] = solDOF[4]*vRel + pressure*v - kOverCv*dedy - u*tauxy - v*tauyy - w*tauyz;

      /* The Cartesian fluxes in the z-direction. */
      const su2double wRel = w - gridVel[2];
      fluxZ[0] = solDOF[0]*wRel;
      fluxZ[1] = solDOF[1]*wRel - tauxz;
      fluxZ[2] = solDOF[2]*wRel - tauyz;
      fluxZ[3] = solDOF[3]*wRel + pressure - tauzz;
      fluxZ[4] = solDOF[4]*wRel + pressure*w - kOverCv*dedz - u*tauxz - v*tauyz - w*tauzz;
    }
  }

  /*--------------------------------------------------------------------------*/
  /*--- Compute the derivatives of the Cartesian fluxes w.r.t. the         ---*/
  /*--- parametric coordinates in the integration points.                  ---*/
  /*--------------------------------------------------------------------------*/

  blasFunctions->Gemm(nInt*nDim, nPad, nDOFs, matDerBasisInt, fluxXDOF, gradFluxXInt, config);
  blasFunctions->Gemm(nInt*nDim, nPad, nDOFs, matDerBasisInt, fluxYDOF, gradFluxYInt, config);
  blasFunctions->Gemm(nInt*nDim, nPad, nDOFs, matDerBasisInt, fluxZDOF, gradFluxZInt, config);

  /*--------------------------------------------------------------------------*/
  /*--- Compute the divergence of the fluxes in the integration points,    ---*/
  /*--- multiplied by the integration weight.                              ---*/
  /*--------------------------------------------------------------------------*/

  /*--- Loop over the number of entities that are treated simultaneously. */
  for(unsigned short simul=0; simul<nSimul; ++simul) {

    /*--- Loop over the integration points of the element. ---*/
    for(unsigned short i=0; i<nInt; ++i) {

      /* Set the pointers for this integration point. */
      const unsigned short offInt  = i*nPad + simul*nVar;
      const su2double *gradFluxXDr = gradFluxXInt + offInt;
      const su2double *gradFluxXDs = gradFluxXDr  + offDerivFluxes;
      const su2double *gradFluxXDt = gradFluxXDs  + offDerivFluxes;
      const su2double *gradFluxYDr = gradFluxYInt + offInt;
      const su2double *gradFluxYDs = gradFluxYDr  + offDerivFluxes;
      const su2double *gradFluxYDt = gradFluxYDs  + offDerivFluxes;
      const su2double *gradFluxZDr = gradFluxZInt + offInt;
      const su2double *gradFluxZDs = gradFluxZDr  + offDerivFluxes;
      const su2double *gradFluxZDt = gradFluxZDs  + offDerivFluxes;
      su2double       *divFluxInt  = divFlux      + offInt;

      /* Easier storage of the metric terms in this integration point.
         THIS IS A TEMPORARY IMPLEMENTATION. WHEN AN ACTUAL MOTION IS SPECIFIED,
         THE DATA FOR THIS SPATIAL INTEGRATION POINT FOR THE CURRENT TIME
         INTEGRATION POINT MUST BE TAKEN. */
      const su2double *metricTerms = elem->metricTerms.data() + i*nMetricPerPoint;

      /* Compute the metric terms multiplied by the integration weight. Note that the
         first term in the metric terms is the Jacobian. */
      const su2double wDrdx = weights[i]*metricTerms[1];
      const su2double wDrdy = weights[i]*metricTerms[2];
      const su2double wDrdz = weights[i]*metricTerms[3];

      const su2double wDsdx = weights[i]*metricTerms[4];
      const su2double wDsdy = weights[i]*metricTerms[5];
      const su2double wDsdz = weights[i]*metricTerms[6];

      const su2double wDtdx = weights[i]*metricTerms[7];
      const su2double wDtdy = weights[i]*metricTerms[8];
      const su2double wDtdz = weights[i]*metricTerms[9];

      /* Compute the divergence of the fluxes, multiplied by the integration weight. */
      divFluxInt[0] = gradFluxXDr[0]*wDrdx + gradFluxXDs[0]*wDsdx + gradFluxXDt[0]*wDtdx
                    + gradFluxYDr[0]*wDrdy + gradFluxYDs[0]*wDsdy + gradFluxYDt[0]*wDtdy
                    + gradFluxZDr[0]*wDrdz + gradFluxZDs[0]*wDsdz + gradFluxZDt[0]*wDtdz;
      divFluxInt[1] = gradFluxXDr[1]*wDrdx + gradFluxXDs[1]*wDsdx + gradFluxXDt[1]*wDtdx
                    + gradFluxYDr[1]*wDrdy + gradFluxYDs[1]*wDsdy + gradFluxYDt[1]*wDtdy
                    + gradFluxZDr[1]*wDrdz + gradFluxZDs[1]*wDsdz + gradFluxZDt[1]*wDtdz;
      divFluxInt[2] = gradFluxXDr[2]*wDrdx + gradFluxXDs[2]*wDsdx + gradFluxXDt[2]*wDtdx
                    + gradFluxYDr[2]*wDrdy + gradFluxYDs[2]*wDsdy + gradFluxYDt[2]*wDtdy
                    + gradFluxZDr[2]*wDrdz + gradFluxZDs[2]*wDsdz + gradFluxZDt[2]*wDtdz;
      divFluxInt[3] = gradFluxXDr[3]*wDrdx + gradFluxXDs[3]*wDsdx + gradFluxXDt[3]*wDtdx
                    + gradFluxYDr[3]*wDrdy + gradFluxYDs[3]*wDsdy + gradFluxYDt[3]*wDtdy
                    + gradFluxZDr[3]*wDrdz + gradFluxZDs[3]*wDsdz + gradFluxZDt[3]*wDtdz;
      divFluxInt[4] = gradFluxXDr[4]*wDrdx + gradFluxXDs[4]*wDsdx + gradFluxXDt[4]*wDtdx
                    + gradFluxYDr[4]*wDrdy + gradFluxYDs[4]*wDsdy + gradFluxYDt[4]*wDtdy
                    + gradFluxZDr[4]*wDrdz + gradFluxZDs[4]*wDsdz + gradFluxZDt[4]*wDtdz;
    }
  }

  /*--------------------------------------------------------------------------*/
  /*--- Add the body force to the divergence of the fluxes, if such a      ---*/
  /*--- force is present.                                                  ---*/
  /*--------------------------------------------------------------------------*/

  if( config->GetBodyForce() ) {

    /* Easier storage of the body force. */
    const su2double *bodyForceVector = config->GetBodyForceVector();

    /* Compute the solution in the integration points of the element.
       Use gradFluxYInt to store this solution. */
    su2double *solInt = gradFluxYInt;

    blasFunctions->Gemm(nInt, nPad, nDOFs, matBasisInt, sol, solInt, config);

    /*--- Loop over the number of entities that are treated simultaneously. */
    for(unsigned short simul=0; simul<nSimul; ++simul) {

      /*--- Loop over the integration points of the element. ---*/
      for(unsigned short i=0; i<nInt; ++i) {

        /* Set the pointers for this integration point. */
        const unsigned short offInt = i*nPad + simul*nVar;
        const su2double *solThisInt = solInt  + offInt;
        su2double       *divFluxInt = divFlux + offInt;

        /* Easier storage of the metric terms in this integration point.
           THIS IS A TEMPORARY IMPLEMENTATION. WHEN AN ACTUAL MOTION IS SPECIFIED,
           THE DATA FOR THIS DOF FOR THE CURRENT TIME INTEGRATION POINT MUST
           BE TAKEN. */
        const su2double *metricTerms = elem->metricTerms.data() + i*nMetricPerPoint;

        /* Compute the velocities. */
        const su2double rhoInv = 1.0/solThisInt[0];
        const su2double u      = solThisInt[1]*rhoInv;
        const su2double v      = solThisInt[2]*rhoInv;
        const su2double w      = solThisInt[3]*rhoInv;

        /* Add the body force to the flux divergence for the momentum and energy
           equation. Note that the source terms are multiplied with minus the
           integration weight in order to be consistent with the formulation of
           the residual. Also note that for the energy source term the absolute
           velocity must be taken and not the relative. */
        const su2double weightJac = weights[i]*metricTerms[0];

        divFluxInt[1] -= weightJac*bodyForceVector[0];
        divFluxInt[2] -= weightJac*bodyForceVector[1];
        divFluxInt[3] -= weightJac*bodyForceVector[2];
        divFluxInt[4] -= weightJac*(u*bodyForceVector[0] + v*bodyForceVector[1]
                       +            w*bodyForceVector[2]);
      }
    }
  }

  /*--------------------------------------------------------------------------*/
  /*--- Add the source terms of the manufactured solution to the divergence---*/
  /*--- of the fluxes, if a manufactured solution is used.                 ---*/
  /*--------------------------------------------------------------------------*/

  if( verificationSolution ) {
    if( verificationSolution->IsManufacturedSolution() ) {

      /*--- Loop over the number of entities that are treated simultaneously. */
      for(unsigned short simul=0; simul<nSimul; ++simul) {

        /*--- Loop over the integration points of the element. ---*/
        for(unsigned short i=0; i<nInt; ++i) {

          /* Set the pointers for this integration point. */
          const unsigned short offInt  = i*nPad + simul*nVar;
          su2double       *divFluxInt = divFlux + offInt;

          /* Set the pointer to the coordinates in this integration point.
             THIS IS A TEMPORARY IMPLEMENTATION. WHEN AN ACTUAL MOTION IS SPECIFIED,
             THE DATA FOR THIS DOF FOR THE CURRENT TIME INTEGRATION POINT MUST
             BE TAKEN. */
          const su2double *coor = elem->coorIntegrationPoints.data() + i*nDim;

          /* Easier storage of the metric terms in this integration point.
             THIS IS A TEMPORARY IMPLEMENTATION. WHEN AN ACTUAL MOTION IS SPECIFIED,
             THE DATA FOR THIS DOF FOR THE CURRENT TIME INTEGRATION POINT MUST
             BE TAKEN. */
          const su2double *metricTerms = elem->metricTerms.data() + i*nMetricPerPoint;
          const su2double weightJac    = weights[i]*metricTerms[0];

          /* Compute the source terms of the manufactured solution.
             THIS IS A TEMPORARY IMPLEMENTATION. FOR AN ACTUAL TIME ACCURATE
             SIMULATION THE CORRECT TIME MUST BE GIVEN TO THIS FUNCTION. */
          su2double sourceMan[5];
          verificationSolution->GetMMSSourceTerm(coor, 0.0, sourceMan);

          /* Add the source terms to the flux divergence. Note that the source
             terms are multiplied with minus the integration weight in order
             to be consistent with the formulation of the residual. */
          divFluxInt[0] -= weightJac*sourceMan[0];
          divFluxInt[1] -= weightJac*sourceMan[1];
          divFluxInt[2] -= weightJac*sourceMan[2];
          divFluxInt[3] -= weightJac*sourceMan[3];
          divFluxInt[4] -= weightJac*sourceMan[4];
        }
      }
    }
  }

  /*--------------------------------------------------------------------------*/
  /*--- Compute the residual in the DOFs, which is the matrix product of   ---*/
  /*--- basisFunctionsIntTrans and divFlux.                                ---*/
  /*--------------------------------------------------------------------------*/

  blasFunctions->Gemm(nDOFs, nPad, nInt, basisFunctionsIntTrans, divFlux, res, config);
}

void CFEMDGNSSolver::ADERDGNonAliasedPredictorResidual2D(CConfig              *config,
                                                              CVolumeElementFEM    *elem,
                                                              const su2double      *sol,
                                                              const unsigned short nSimul,
                                                              const unsigned short nPad,
                                                              su2double            *res,
                                                              su2double            *work) {
  SU2_ZONE_SCOPED

  /* Constant factor present in the heat flux vector, the inverse of
     the specific heat at constant volume and ratio lambdaOverMu. */
  const su2double factHeatFluxLam  =  gamma/prandtlLam;
  const su2double factHeatFluxTurb =  gamma/prandtlTurb;
  const su2double gasConstant      =  config->GetGasConstantND();
  const su2double cvInv             =  gammaMinusOne/gasConstant;
  const su2double lambdaOverMu      = -TWO3;

  /*--- Get the necessary information from the standard element. ---*/
  const unsigned short ind                = elem->indStandardElement;
  const unsigned short nInt               = standardElementsSol[ind].GetNIntegration();
  const unsigned short nDOFs              = elem->nDOFsSol;
  const su2double *matBasisInt            = standardElementsSol[ind].GetMatBasisFunctionsIntegration();
  const su2double *mat2ndDerBasisInt      = standardElementsSol[ind].GetMat2ndDerBasisFunctionsInt();
  const su2double *basisFunctionsIntTrans = standardElementsSol[ind].GetBasisFunctionsIntegrationTrans();
  const su2double *weights                = standardElementsSol[ind].GetWeightsIntegration();

  unsigned short nPoly = standardElementsSol[ind].GetNPoly();
  if(nPoly == 0) nPoly = 1;

  /* Check if a body force is present and set it accordingly. */
  su2double bodyForceX = 0.0, bodyForceY = 0.0;
  if( config->GetBodyForce() ) {
    const su2double *bodyForceVector = config->GetBodyForceVector();
    bodyForceX = bodyForceVector[0];
    bodyForceY = bodyForceVector[1];
  }

  /* Compute the length scale of the current element for the LES. */
  const su2double lenScale = elem->lenScale/nPoly;

  /* Set the pointers for solAndGradInt and divFlux to work. The same array
     can be used for both help arrays. */
  su2double *solAndGradInt = work;
  su2double *divFlux       = work;

  /* Determine the offset between the solution variables and the r-derivatives,
     which is also the offset between the r- and s-derivatives in the
     integration points. */
  const unsigned short offDerivInt = nPad*nInt;

  /* Set the pointer for the second derivatives such that they are stored
     after the first derivatives. */
  su2double *secDerSol = solAndGradInt + 3*nPad*nInt;   /*(nDim+1)*nPad*nInt. */

  /* Store the number of metric points per integration point for readability. */
  const unsigned short nMetricPerPoint = 5;  /* nDim*nDim + 1. */

  /* Store the number of additional metric points per integration point, which
     are needed to compute the second derivatives. These terms take the
     non-constant metric into account. */
  const unsigned short nMetric2ndDerPerPoint = 6; /*nDim*(nDim + nDim*(nDim-1)/2). */

  /*--------------------------------------------------------------------------*/
  /*--- Interpolate the solution variables to the integration points and   ---*/
  /*--- also determine the first and second derivatives of these variables ---*/
  /*--- in the integration points. All derivatives are w.r.t. the          ---*/
  /*--- parametric coordinates.                                            ---*/
  /*--------------------------------------------------------------------------*/

  /* Compute the solution and the derivatives w.r.t. the parametric coordinates
     in the integration points. The first argument is nInt*(nDim+1). */
  blasFunctions->Gemm(nInt*3, nPad, nDOFs, matBasisInt, sol, solAndGradInt, config);

  /* Compute the second derivatives w.r.t. the parametric coordinates
     in the integration points. */
  blasFunctions->Gemm(nInt*3, nPad, nDOFs, mat2ndDerBasisInt, sol, secDerSol, config);

  /*--------------------------------------------------------------------------*/
  /*--- Compute the divergence of viscous fluxes, multiplied by the        ---*/
  /*--- integration weight in the integration points of the element.       ---*/
  /*--------------------------------------------------------------------------*/

  /*--- Loop over the number of entities that are treated simultaneously. */
  for(unsigned short simul=0; simul<nSimul; ++simul) {

    /*--- Loop over the integration points. ---*/
    for(unsigned short i=0; i<nInt; ++i) {

      /* Easier storage of the locations where the solution and the gradient
         data of this integration point start. */
      const unsigned short offInt = nPad*i + simul*nVar;
      const su2double *sol   = solAndGradInt + offInt;
      const su2double *solDr = sol   + offDerivInt;
      const su2double *solDs = solDr + offDerivInt;

      /* Easier storage of the locations where the second derivatives are
         stored for this integration point. */
      const su2double *solDrDr = secDerSol + offInt;
      const su2double *solDrDs = solDrDr   + offDerivInt;
      const su2double *solDsDs = solDrDs   + offDerivInt;

      /* Compute the velocities, pressure and total enthalpy
         in this integration point. */
      const su2double rho = sol[0];
      const su2double ru  = sol[1];
      const su2double rv  = sol[2];
      const su2double rE  = sol[3];

      const su2double rhoInv       = 1.0/rho;
      const su2double u            = rhoInv*ru;
      const su2double v            = rhoInv*rv;
      const su2double kinEnergy    = 0.5*(u*u + v*v);
      const su2double totalEnergy  = rhoInv*rE;
      const su2double staticEnergy = totalEnergy - kinEnergy;

      fluidModel->SetTDStateRhoe(rho, staticEnergy);
      const su2double pressure = fluidModel->GetPressure();
      const su2double htot     = rhoInv*(rE + pressure);

      /* Compute the laminar viscosity and its derivative w.r.t. temperature. */
      const su2double viscosityLam = fluidModel->GetLaminarViscosity();
      const su2double dViscLamdT   = fluidModel->GetdmudTRho();

      /* Set the pointer to the grid velocities in this integration point.
         THIS IS A TEMPORARY IMPLEMENTATION. WHEN AN ACTUAL MOTION IS SPECIFIED,
         THE DATA FOR THIS SPATIAL INTEGRATION POINT FOR THE CURRENT TIME
         INTEGRATION POINT MUST BE TAKEN. */
      const su2double *gridVel = elem->gridVelocities.data() + 2*i; /* nDim*i. */

      /* Easier storage of the metric terms in this integration point.
         THIS IS A TEMPORARY IMPLEMENTATION. WHEN AN ACTUAL MOTION IS SPECIFIED,
         THE DATA FOR THIS SPATIAL INTEGRATION POINT FOR THE CURRENT TIME
         INTEGRATION POINT MUST BE TAKEN. */
      const su2double *metricTerms = elem->metricTerms.data() + i*nMetricPerPoint;

      /* Compute the true metric terms. Note in metricTerms the actual metric
         terms multiplied by the Jacobian are stored. */
      const su2double jac    = metricTerms[0];
      const su2double jacInv = 1.0/jac;

      const su2double drdx = jacInv*metricTerms[1];
      const su2double drdy = jacInv*metricTerms[2];
      const su2double dsdx = jacInv*metricTerms[3];
      const su2double dsdy = jacInv*metricTerms[4];

      /* Compute the Cartesian gradients of the independent solution
         variables from the gradients in parametric coordinates and the
         metric terms in this integration point. */
      const su2double drhodx = solDr[0]*drdx + solDs[0]*dsdx;
      const su2double drudx  = solDr[1]*drdx + solDs[1]*dsdx;
      const su2double drvdx  = solDr[2]*drdx + solDs[2]*dsdx;
      const su2double drEdx  = solDr[3]*drdx + solDs[3]*dsdx;

      const su2double drhody = solDr[0]*drdy + solDs[0]*dsdy;
      const su2double drudy  = solDr[1]*drdy + solDs[1]*dsdy;
      const su2double drvdy  = solDr[2]*drdy + solDs[2]*dsdy;
      const su2double drEdy  = solDr[3]*drdy + solDs[3]*dsdy;

      /* Pointer to the necessary additional metric terms needed to compute
         the Cartesian second derivatives for this integration point.
         HIS IS A TEMPORARY IMPLEMENTATION. WHEN AN ACTUAL MOTION IS SPECIFIED,
         THE DATA FOR THIS SPATIAL INTEGRATION POINT FOR THE CURRENT TIME
         INTEGRATION POINT MUST BE TAKEN. */
      const su2double *metricTerms2ndDer = elem->metricTerms2ndDer.data()
                                         + i*nMetric2ndDerPerPoint;

      /* Compute the Cartesian second derivatives of the independent solution
         variables from the gradients and second derivatives in parametric
         coordinates and the metric terms and its derivatives w.r.t. the
         parametric coordinates. */
      const su2double d2rhodxdx = solDrDr[0]*drdx*drdx + solDsDs[0]*dsdx*dsdx
                                + 2.0*solDrDs[0]*drdx*dsdx
                                + solDr[0]*metricTerms2ndDer[0] + solDs[0]*metricTerms2ndDer[1];
      const su2double d2rudxdx  = solDrDr[1]*drdx*drdx + solDsDs[1]*dsdx*dsdx
                                + 2.0*solDrDs[1]*drdx*dsdx
                                + solDr[1]*metricTerms2ndDer[0] + solDs[1]*metricTerms2ndDer[1];
      const su2double d2rvdxdx  = solDrDr[2]*drdx*drdx + solDsDs[2]*dsdx*dsdx
                                + 2.0*solDrDs[2]*drdx*dsdx
                                + solDr[2]*metricTerms2ndDer[0] + solDs[2]*metricTerms2ndDer[1];
      const su2double d2rEdxdx  = solDrDr[3]*drdx*drdx + solDsDs[3]*dsdx*dsdx
                                + 2.0*solDrDs[3]*drdx*dsdx
                                + solDr[3]*metricTerms2ndDer[0] + solDs[3]*metricTerms2ndDer[1];

      const su2double d2rhodydy = solDrDr[0]*drdy*drdy + solDsDs[0]*dsdy*dsdy
                                + 2.0*solDrDs[0]*drdy*dsdy
                                + solDr[0]*metricTerms2ndDer[4] + solDs[0]*metricTerms2ndDer[5];
      const su2double d2rudydy  = solDrDr[1]*drdy*drdy + solDsDs[1]*dsdy*dsdy
                                + 2.0*solDrDs[1]*drdy*dsdy
                                + solDr[1]*metricTerms2ndDer[4] + solDs[1]*metricTerms2ndDer[5];
      const su2double d2rvdydy  = solDrDr[2]*drdy*drdy + solDsDs[2]*dsdy*dsdy
                                + 2.0*solDrDs[2]*drdy*dsdy
                                + solDr[2]*metricTerms2ndDer[4] + solDs[2]*metricTerms2ndDer[5];
      const su2double d2rEdydy  = solDrDr[3]*drdy*drdy + solDsDs[3]*dsdy*dsdy
                                + 2.0*solDrDs[3]*drdy*dsdy
                                + solDr[3]*metricTerms2ndDer[4] + solDs[3]*metricTerms2ndDer[5];

      const su2double d2rhodxdy = solDrDr[0]*drdx*drdy + solDsDs[0]*dsdx*dsdy
                                + solDrDs[0]*(drdx*dsdy + dsdx*drdy)
                                + solDr[0]*metricTerms2ndDer[2] + solDs[0]*metricTerms2ndDer[3];
      const su2double d2rudxdy  = solDrDr[1]*drdx*drdy + solDsDs[1]*dsdx*dsdy
                                + solDrDs[1]*(drdx*dsdy + dsdx*drdy)
                                + solDr[1]*metricTerms2ndDer[2] + solDs[1]*metricTerms2ndDer[3];
      const su2double d2rvdxdy  = solDrDr[2]*drdx*drdy + solDsDs[2]*dsdx*dsdy
                                + solDrDs[2]*(drdx*dsdy + dsdx*drdy)
                                + solDr[2]*metricTerms2ndDer[2] + solDs[2]*metricTerms2ndDer[3];

      /* Compute the Cartesian gradients of the pressure, velocity components,
         static energy and dynamic viscosity. */
      const su2double dpdx = gammaMinusOne*(drEdx + kinEnergy*drhodx
                           -                  u*drudx - v*drvdx);
      const su2double dpdy = gammaMinusOne*(drEdy + kinEnergy*drhody
                           -                  u*drudy - v*drvdy);

      const su2double dudx = rhoInv*(drudx - u*drhodx);
      const su2double dudy = rhoInv*(drudy - u*drhody);
      const su2double dvdx = rhoInv*(drvdx - v*drhodx);
      const su2double dvdy = rhoInv*(drvdy - v*drhody);

      const su2double dedx = rhoInv*(drEdx - totalEnergy*drhodx) - u*dudx - v*dvdx;
      const su2double dedy = rhoInv*(drEdy - totalEnergy*drhody) - u*dudy - v*dvdy;

      const su2double dViscLamdx = cvInv*dedx*dViscLamdT;
      const su2double dViscLamdy = cvInv*dedy*dViscLamdT;

      /* Compute the second derivatives of the velocity components. */
      const su2double d2udxdx = rhoInv*(d2rudxdx - u*d2rhodxdx
                              +         2.0*rhoInv*drhodx*(u*drhodx - drudx));
      const su2double d2udydy = rhoInv*(d2rudydy - u*d2rhodydy
                              +         2.0*rhoInv*drhody*(u*drhody - drudy));
      const su2double d2udxdy = rhoInv*(d2rudxdy - u*d2rhodxdy
                              +         rhoInv*(drhodx*(u*drhody - drudy)
                              +                 drhody*(u*drhodx - drudx)));

      const su2double d2vdxdx = rhoInv*(d2rvdxdx - v*d2rhodxdx
                              +         2.0*rhoInv*drhodx*(v*drhodx - drvdx));
      const su2double d2vdydy = rhoInv*(d2rvdydy - v*d2rhodydy
                              +         2.0*rhoInv*drhody*(v*drhody - drvdy));
      const su2double d2vdxdy = rhoInv*(d2rvdxdy - v*d2rhodxdy
                              +         rhoInv*(drhodx*(v*drhody - drvdy)
                              +                 drhody*(v*drhodx - drvdx)));

      /* Compute the second derivatives of the static energy. Note that this
         term appears in the heat flux and therefore only the pure second
         derivatives are needed. Hence, the cross-derivatives are omitted. */
      const su2double d2edxdx = rhoInv*(d2rEdxdx - totalEnergy*d2rhodxdx
                              +         2.0*rhoInv*drhodx*(totalEnergy*drhodx - drEdx))
                              -         u*d2udxdx - dudx*dudx - v*d2vdxdx - dvdx*dvdx;
      const su2double d2edydy = rhoInv*(d2rEdydy - totalEnergy*d2rhodydy
                              +         2.0*rhoInv*drhody*(totalEnergy*drhody - drEdy))
                              -         u*d2udydy - dudy*dudy - v*d2vdydy - dvdy*dvdy;

      /* If an SGS model is used the eddy viscosity and its spatial
         derivatives must be computed. */
      su2double viscosityTurb = 0.0;
      su2double dViscTurbdx = 0.0, dViscTurbdy = 0.0;

      if( sgsModelUsed ) {
        const su2double dist = elem->wallDistance[i];
        viscosityTurb = sgsModel->ComputeEddyViscosity2D(rho, dudx, dudy, dvdx,
                                                          dvdy, lenScale, dist);

        sgsModel->ComputeGradEddyViscosity2D(rho, drhodx, drhody, dudx, dudy,
                                              dvdx, dvdy, d2udxdx, d2udydy, d2udxdy,
                                              d2vdxdx, d2vdydy, d2vdxdy, lenScale,
                                              dist, dViscTurbdx, dViscTurbdy);
      }

      /* Compute the total viscosity, the total heat conductivity and their
         gradients. Note that the heat conductivity is divided by the Cv,
         because gradients of internal energy are computed and not temperature. */
      const su2double viscosity = viscosityLam + viscosityTurb;
      const su2double kOverCv = viscosityLam *factHeatFluxLam
                              + viscosityTurb*factHeatFluxTurb;

      const su2double dViscDx = dViscLamdx + dViscTurbdx;
      const su2double dViscDy = dViscLamdy + dViscTurbdy;

      const su2double dkOverCvdx = dViscLamdx *factHeatFluxLam
                                 + dViscTurbdx*factHeatFluxTurb;
      const su2double dkOverCvdy = dViscLamdy *factHeatFluxLam
                                 + dViscTurbdy*factHeatFluxTurb;

      /* Abbreviations, which make it easier to compute the divergence term. */
      const su2double abv1 = drudx + drvdy;
      const su2double abv2 = u*drhodx + v*drhody;
      const su2double abv3 = u*(drEdx + dpdx) + v*(drEdy + dpdy);
      const su2double abv4 = dudx + dvdy;

      /* Compute the divergence of the grid velocity.
         SET TO ZERO FOR NOW. THIS IS NOT CORRECT!!!!. */
      const su2double divGridVel = 0.0;

      /* Set the pointer to store the divergence terms for this integration
         point and compute these terms, multiplied by the integration weight
         and Jacobian. */
      const su2double weightJac = weights[i]*jac;
      su2double *divFluxInt     = divFlux + offInt;

      divFluxInt[0] = weightJac*(abv1 - rho*divGridVel
                    -            gridVel[0]*drhodx - gridVel[1]*drhody);
      divFluxInt[1] = weightJac*(dpdx + u*(abv1-abv2) - lambdaOverMu*abv4*dViscDx
                    +            u*drudx + v*drudy
                    -            lambdaOverMu*viscosity*(d2udxdx + d2vdxdy)
                    -            viscosity*(2.0*d2udxdx + d2udydy + d2vdxdy)
                    -            2.0*dViscDx*dudx - dViscDy*(dudy+dvdx)
                    -            ru*divGridVel
                    -            gridVel[0]*drudx - gridVel[1]*drudy);
      divFluxInt[2] = weightJac*(dpdy + v*(abv1-abv2) - lambdaOverMu*abv4*dViscDy
                    +            u*drvdx + v*drvdy
                    -            lambdaOverMu*viscosity*(d2udxdy + d2vdydy)
                    -            viscosity*(2.0*d2vdydy + d2vdxdx + d2udxdy)
                    -            dViscDx*(dudy + dvdx) - 2.0*dViscDy*dvdy
                    -            rv*divGridVel
                    -            gridVel[0]*drvdx - gridVel[1]*drvdy);
      divFluxInt[3] = weightJac*(abv3 + htot*(abv1 - abv2)
                    -            abv4*lambdaOverMu*(viscosity*abv4 + u*dViscDx + v*dViscDy)
                    -            dkOverCvdx*dedx - dkOverCvdy*dedy - kOverCv*(d2edxdx + d2edydy)
                    -            (viscosity*dudx + u*dViscDx)*2.0*dudx
                    -            (viscosity*dvdy + v*dViscDy)*2.0*dvdy
                    -            (viscosity*dudy + u*dViscDy + viscosity*dvdx + v*dViscDx)*(dudy + dvdx)
                    -            viscosity*u*(d2udxdx+d2udydy + (1.0+lambdaOverMu)*(d2udxdx+d2vdxdy))
                    -            viscosity*v*(d2vdxdx+d2vdydy + (1.0+lambdaOverMu)*(d2udxdy+d2vdydy))
                    -            rE*divGridVel
                    -            gridVel[0]*drEdx - gridVel[1]*drEdy);

      /* Add the body force to the flux divergence for the momentum and energy
         equation. Note that the source terms are multiplied with minus the
         integration weight in order to be consistent with the formulation of
         the residual. Also note that for the energy source term the absolute
         velocity must be taken and not the relative. */
      divFluxInt[1] -= weightJac*bodyForceX;
      divFluxInt[2] -= weightJac*bodyForceY;
      divFluxInt[3] -= weightJac*(u*bodyForceX + v*bodyForceY);
    }
  }

  /*--------------------------------------------------------------------------*/
  /*--- Add the source terms of the manufactured solution to the divergence---*/
  /*--- of the fluxes, if a manufactured solution is used.                 ---*/
  /*--------------------------------------------------------------------------*/

  if( verificationSolution ) {
    if( verificationSolution->IsManufacturedSolution() ) {

      /*--- Loop over the number of entities that are treated simultaneously. */
      for(unsigned short simul=0; simul<nSimul; ++simul) {

        /*--- Loop over the integration points of the element. ---*/
        for(unsigned short i=0; i<nInt; ++i) {

          /* Set the pointers for this integration point. */
          const unsigned short offInt  = i*nPad + simul*nVar;
          su2double       *divFluxInt = divFlux + offInt;

          /* Set the pointer to the coordinates in this integration point.
             THIS IS A TEMPORARY IMPLEMENTATION. WHEN AN ACTUAL MOTION IS SPECIFIED,
             THE DATA FOR THIS DOF FOR THE CURRENT TIME INTEGRATION POINT MUST
             BE TAKEN. */
          const su2double *coor = elem->coorIntegrationPoints.data() + i*nDim;

          /* Easier storage of the metric terms in this integration point.
             THIS IS A TEMPORARY IMPLEMENTATION. WHEN AN ACTUAL MOTION IS SPECIFIED,
             THE DATA FOR THIS DOF FOR THE CURRENT TIME INTEGRATION POINT MUST
             BE TAKEN. */
          const su2double *metricTerms = elem->metricTerms.data() + i*nMetricPerPoint;
          const su2double weightJac    = weights[i]*metricTerms[0];

          /* Compute the source terms of the manufactured solution.
             THIS IS A TEMPORARY IMPLEMENTATION. FOR AN ACTUAL TIME ACCURATE
             SIMULATION THE CORRECT TIME MUST BE GIVEN TO THIS FUNCTION. */
          su2double sourceMan[4];
          verificationSolution->GetMMSSourceTerm(coor, 0.0, sourceMan);

          /* Add the source terms to the flux divergence. Note that the source
             terms are multiplied with minus the integration weight in order
             to be consistent with the formulation of the residual. */
          divFluxInt[0] -= weightJac*sourceMan[0];
          divFluxInt[1] -= weightJac*sourceMan[1];
          divFluxInt[2] -= weightJac*sourceMan[2];
          divFluxInt[3] -= weightJac*sourceMan[3];
        }
      }
    }
  }

  /*--------------------------------------------------------------------------*/
  /*--- Compute the residual in the DOFs, which is the matrix product of   ---*/
  /*--- basisFunctionsIntTrans and divFlux.                                ---*/
  /*--------------------------------------------------------------------------*/

  blasFunctions->Gemm(nDOFs, nPad, nInt, basisFunctionsIntTrans, divFlux, res, config);
}

void CFEMDGNSSolver::ADERDGNonAliasedPredictorResidual3D(CConfig              *config,
                                                              CVolumeElementFEM    *elem,
                                                              const su2double      *sol,
                                                              const unsigned short nSimul,
                                                              const unsigned short nPad,
                                                              su2double            *res,
                                                              su2double            *work) {
  SU2_ZONE_SCOPED

  /* Constant factor present in the heat flux vector, the inverse of
     the specific heat at constant volume and ratio lambdaOverMu. */
  const su2double factHeatFluxLam  =  gamma/prandtlLam;
  const su2double factHeatFluxTurb =  gamma/prandtlTurb;
  const su2double gasConstant      =  config->GetGasConstantND();
  const su2double cvInv             =  gammaMinusOne/gasConstant;
  const su2double lambdaOverMu      = -TWO3;

  /*--- Get the necessary information from the standard element. ---*/
  const unsigned short ind                = elem->indStandardElement;
  const unsigned short nInt               = standardElementsSol[ind].GetNIntegration();
  const unsigned short nDOFs              = elem->nDOFsSol;
  const su2double *matBasisInt            = standardElementsSol[ind].GetMatBasisFunctionsIntegration();
  const su2double *mat2ndDerBasisInt      = standardElementsSol[ind].GetMat2ndDerBasisFunctionsInt();
  const su2double *basisFunctionsIntTrans = standardElementsSol[ind].GetBasisFunctionsIntegrationTrans();
  const su2double *weights                = standardElementsSol[ind].GetWeightsIntegration();

  unsigned short nPoly = standardElementsSol[ind].GetNPoly();
  if(nPoly == 0) nPoly = 1;

  /* Check if a body force is present and set it accordingly. */
  su2double bodyForceX = 0.0, bodyForceY = 0.0, bodyForceZ = 0.0;
  if( config->GetBodyForce() ) {
    const su2double *bodyForceVector = config->GetBodyForceVector();
    bodyForceX = bodyForceVector[0];
    bodyForceY = bodyForceVector[1];
    bodyForceZ = bodyForceVector[2];
  }

  /* Compute the length scale of the current element for the LES. */
  const su2double lenScale = elem->lenScale/nPoly;

  /* Set the pointers for solAndGradInt and divFlux to work. The same array
     can be used for both help arrays. */
  su2double *solAndGradInt = work;
  su2double *divFlux       = work;

  /* Determine the offset between the solution variables and the r-derivatives,
     which is also the offset between the r- and s-derivatives in the
     integration points. */
  const unsigned short offDerivInt = nPad*nInt;

  /* Set the pointer for the second derivatives such that they are stored
     after the first derivatives. */
  su2double *secDerSol = solAndGradInt + 4*nPad*nInt;  /*(nDim+1)*nPad*nInt. */

  /* Store the number of metric points per integration point for readability. */
  const unsigned short nMetricPerPoint = 10;  /* nDim*nDim + 1. */

  /* Store the number of additional metric points per integration point, which
     are needed to compute the second derivatives. These terms take the
     non-constant metric into account. */
  const unsigned short nMetric2ndDerPerPoint = 18; /*nDim*(nDim + nDim*(nDim-1)/2). */

  /*--------------------------------------------------------------------------*/
  /*--- Interpolate the solution variables to the integration points and   ---*/
  /*--- also determine the first and second derivatives of these variables ---*/
  /*--- in the integration points. All derivatives are w.r.t. the          ---*/
  /*--- parametric coordinates.                                            ---*/
  /*--------------------------------------------------------------------------*/

  /* Compute the solution and the derivatives w.r.t. the parametric coordinates
     in the integration points. The first argument is nInt*(nDim+1). */
  blasFunctions->Gemm(nInt*4, nPad, nDOFs, matBasisInt, sol, solAndGradInt, config);

  /* Compute the second derivatives w.r.t. the parametric coordinates
     in the integration points. */
  blasFunctions->Gemm(nInt*6, nPad, nDOFs, mat2ndDerBasisInt, sol, secDerSol, config);

  /*--------------------------------------------------------------------------*/
  /*--- Compute the divergence of viscous fluxes, multiplied by the        ---*/
  /*--- integration weight in the integration points of the element.       ---*/
  /*--------------------------------------------------------------------------*/

  /*--- Loop over the number of entities that are treated simultaneously. */
  for(unsigned short simul=0; simul<nSimul; ++simul) {

    /*--- Loop over the integration points. ---*/
    for(unsigned short i=0; i<nInt; ++i) {

      /* Easier storage of the locations where the solution and the gradient
         data of this integration point start. */
      const unsigned short offInt = nPad*i + simul*nVar;
      const su2double *sol   = solAndGradInt + offInt;
      const su2double *solDr = sol   + offDerivInt;
      const su2double *solDs = solDr + offDerivInt;
      const su2double *solDt = solDs + offDerivInt;

      /* Easier storage of the locations where the second derivatives are
         stored for this integration point. */
      const su2double *solDrDr = secDerSol + offInt;
      const su2double *solDrDs = solDrDr   + offDerivInt;
      const su2double *solDsDs = solDrDs   + offDerivInt;
      const su2double *solDrDt = solDsDs   + offDerivInt;
      const su2double *solDsDt = solDrDt   + offDerivInt;
      const su2double *solDtDt = solDsDt   + offDerivInt;

      /* Compute the velocities, pressure and total enthalpy
         in this integration point. */
      const su2double rho = sol[0];
      const su2double ru  = sol[1];
      const su2double rv  = sol[2];
      const su2double rw  = sol[3];
      const su2double rE  = sol[4];

      const su2double rhoInv       = 1.0/rho;
      const su2double u            = rhoInv*ru;
      const su2double v            = rhoInv*rv;
      const su2double w            = rhoInv*rw;
      const su2double kinEnergy    = 0.5*(u*u + v*v + w*w);
      const su2double totalEnergy  = rhoInv*rE;
      const su2double staticEnergy = totalEnergy - kinEnergy;

      fluidModel->SetTDStateRhoe(rho, staticEnergy);
      const su2double pressure = fluidModel->GetPressure();
      const su2double htot     = rhoInv*(rE + pressure);

       /* Compute the laminar viscosity and its derivative w.r.t. temperature. */
      const su2double viscosityLam = fluidModel->GetLaminarViscosity();
      const su2double dViscLamdT   = fluidModel->GetdmudTRho();

      /* Set the pointer to the grid velocities in this integration point.
         THIS IS A TEMPORARY IMPLEMENTATION. WHEN AN ACTUAL MOTION IS SPECIFIED,
         THE DATA FOR THIS SPATIAL INTEGRATION POINT FOR THE CURRENT TIME
         INTEGRATION POINT MUST BE TAKEN. */
      const su2double *gridVel = elem->gridVelocities.data() + 3*i; /* nDim*i. */

      /* Easier storage of the metric terms in this integration point.
         THIS IS A TEMPORARY IMPLEMENTATION. WHEN AN ACTUAL MOTION IS SPECIFIED,
         THE DATA FOR THIS SPATIAL INTEGRATION POINT FOR THE CURRENT TIME
         INTEGRATION POINT MUST BE TAKEN. */
      const su2double *metricTerms = elem->metricTerms.data() + i*nMetricPerPoint;

      /* Compute the true metric terms. Note in metricTerms the actual metric
         terms multiplied by the Jacobian are stored. */
      const su2double jac    = metricTerms[0];
      const su2double jacInv = 1.0/jac;

      const su2double drdx = jacInv*metricTerms[1];
      const su2double drdy = jacInv*metricTerms[2];
      const su2double drdz = jacInv*metricTerms[3];

      const su2double dsdx = jacInv*metricTerms[4];
      const su2double dsdy = jacInv*metricTerms[5];
      const su2double dsdz = jacInv*metricTerms[6];

      const su2double dtdx = jacInv*metricTerms[7];
      const su2double dtdy = jacInv*metricTerms[8];
      const su2double dtdz = jacInv*metricTerms[9];

      /* Compute the Cartesian gradients of the independent solution
         variables from the gradients in parametric coordinates and the
         metric terms in this integration point. */
      const su2double drhodx = solDr[0]*drdx + solDs[0]*dsdx + solDt[0]*dtdx;
      const su2double drudx  = solDr[1]*drdx + solDs[1]*dsdx + solDt[1]*dtdx;
      const su2double drvdx  = solDr[2]*drdx + solDs[2]*dsdx + solDt[2]*dtdx;
      const su2double drwdx  = solDr[3]*drdx + solDs[3]*dsdx + solDt[3]*dtdx;
      const su2double drEdx  = solDr[4]*drdx + solDs[4]*dsdx + solDt[4]*dtdx;

      const su2double drhody = solDr[0]*drdy + solDs[0]*dsdy + solDt[0]*dtdy;
      const su2double drudy  = solDr[1]*drdy + solDs[1]*dsdy + solDt[1]*dtdy;
      const su2double drvdy  = solDr[2]*drdy + solDs[2]*dsdy + solDt[2]*dtdy;
      const su2double drwdy  = solDr[3]*drdy + solDs[3]*dsdy + solDt[3]*dtdy;
      const su2double drEdy  = solDr[4]*drdy + solDs[4]*dsdy + solDt[4]*dtdy;

      const su2double drhodz = solDr[0]*drdz + solDs[0]*dsdz + solDt[0]*dtdz;
      const su2double drudz  = solDr[1]*drdz + solDs[1]*dsdz + solDt[1]*dtdz;
      const su2double drvdz  = solDr[2]*drdz + solDs[2]*dsdz + solDt[2]*dtdz;
      const su2double drwdz  = solDr[3]*drdz + solDs[3]*dsdz + solDt[3]*dtdz;
      const su2double drEdz  = solDr[4]*drdz + solDs[4]*dsdz + solDt[4]*dtdz;

      /* Pointer to the necessary additional metric terms needed to compute
         the Cartesian second derivatives for this integration point.
         HIS IS A TEMPORARY IMPLEMENTATION. WHEN AN ACTUAL MOTION IS SPECIFIED,
         THE DATA FOR THIS SPATIAL INTEGRATION POINT FOR THE CURRENT TIME
         INTEGRATION POINT MUST BE TAKEN. */
      const su2double *metricTerms2ndDer = elem->metricTerms2ndDer.data()
                                         + i*nMetric2ndDerPerPoint;

      /* Compute the Cartesian second derivatives of the independent solution
         variables from the gradients and second derivatives in parametric
         coordinates and the metric terms and its derivatives w.r.t. the
         parametric coordinates. */
      const su2double d2rhodxdx = solDrDr[0]*drdx*drdx + solDsDs[0]*dsdx*dsdx + solDtDt[0]*dtdx*dtdx
                                + 2.0*(solDrDs[0]*drdx*dsdx + solDrDt[0]*drdx*dtdx + solDsDt[0]*dsdx*dtdx)
                                + solDr[0]*metricTerms2ndDer[0] + solDs[0]*metricTerms2ndDer[1]
                                + solDt[0]*metricTerms2ndDer[2];
      const su2double d2rudxdx  = solDrDr[1]*drdx*drdx + solDsDs[1]*dsdx*dsdx + solDtDt[1]*dtdx*dtdx
                                + 2.0*(solDrDs[1]*drdx*dsdx + solDrDt[1]*drdx*dtdx + solDsDt[1]*dsdx*dtdx)
                                + solDr[1]*metricTerms2ndDer[0] + solDs[1]*metricTerms2ndDer[1]
                                + solDt[1]*metricTerms2ndDer[2];
      const su2double d2rvdxdx  = solDrDr[2]*drdx*drdx + solDsDs[2]*dsdx*dsdx + solDtDt[2]*dtdx*dtdx
                                + 2.0*(solDrDs[2]*drdx*dsdx + solDrDt[2]*drdx*dtdx + solDsDt[2]*dsdx*dtdx)
                                + solDr[2]*metricTerms2ndDer[0] + solDs[2]*metricTerms2ndDer[1]
                                + solDt[2]*metricTerms2ndDer[2];
      const su2double d2rwdxdx  = solDrDr[3]*drdx*drdx + solDsDs[3]*dsdx*dsdx + solDtDt[3]*dtdx*dtdx
                                + 2.0*(solDrDs[3]*drdx*dsdx + solDrDt[3]*drdx*dtdx + solDsDt[3]*dsdx*dtdx)
                                + solDr[3]*metricTerms2ndDer[0] + solDs[3]*metricTerms2ndDer[1]
                                + solDt[3]*metricTerms2ndDer[2];
      const su2double d2rEdxdx  = solDrDr[4]*drdx*drdx + solDsDs[4]*dsdx*dsdx + solDtDt[4]*dtdx*dtdx
                                + 2.0*(solDrDs[4]*drdx*dsdx + solDrDt[4]*drdx*dtdx + solDsDt[4]*dsdx*dtdx)
                                + solDr[4]*metricTerms2ndDer[0] + solDs[4]*metricTerms2ndDer[1]
                                + solDt[4]*metricTerms2ndDer[2];

      const su2double d2rhodydy = solDrDr[0]*drdy*drdy + solDsDs[0]*dsdy*dsdy + solDtDt[0]*dtdy*dtdy
                                + 2.0*(solDrDs[0]*drdy*dsdy + solDrDt[0]*drdy*dtdy + solDsDt[0]*dsdy*dtdy)
                                + solDr[0]*metricTerms2ndDer[6] + solDs[0]*metricTerms2ndDer[7]
                                + solDt[0]*metricTerms2ndDer[8];
      const su2double d2rudydy  = solDrDr[1]*drdy*drdy + solDsDs[1]*dsdy*dsdy + solDtDt[1]*dtdy*dtdy
                                + 2.0*(solDrDs[1]*drdy*dsdy + solDrDt[1]*drdy*dtdy + solDsDt[1]*dsdy*dtdy)
                                + solDr[1]*metricTerms2ndDer[6] + solDs[1]*metricTerms2ndDer[7]
                                + solDt[1]*metricTerms2ndDer[8];
      const su2double d2rvdydy  = solDrDr[2]*drdy*drdy + solDsDs[2]*dsdy*dsdy + solDtDt[2]*dtdy*dtdy
                                + 2.0*(solDrDs[2]*drdy*dsdy + solDrDt[2]*drdy*dtdy + solDsDt[2]*dsdy*dtdy)
                                + solDr[2]*metricTerms2ndDer[6] + solDs[2]*metricTerms2ndDer[7]
                                + solDt[2]*metricTerms2ndDer[8];
      const su2double d2rwdydy  = solDrDr[3]*drdy*drdy + solDsDs[3]*dsdy*dsdy + solDtDt[3]*dtdy*dtdy
                                + 2.0*(solDrDs[3]*drdy*dsdy + solDrDt[3]*drdy*dtdy + solDsDt[3]*dsdy*dtdy)
                                + solDr[3]*metricTerms2ndDer[6] + solDs[3]*metricTerms2ndDer[7]
                                + solDt[3]*metricTerms2ndDer[8];
      const su2double d2rEdydy  = solDrDr[4]*drdy*drdy + solDsDs[4]*dsdy*dsdy + solDtDt[4]*dtdy*dtdy
                                + 2.0*(solDrDs[4]*drdy*dsdy + solDrDt[4]*drdy*dtdy + solDsDt[4]*dsdy*dtdy)
                                + solDr[4]*metricTerms2ndDer[6] + solDs[4]*metricTerms2ndDer[7]
                                + solDt[4]*metricTerms2ndDer[8];

      const su2double d2rhodzdz = solDrDr[0]*drdz*drdz + solDsDs[0]*dsdz*dsdz + solDtDt[0]*dtdz*dtdz
                                + 2.0*(solDrDs[0]*drdz*dsdz + solDrDt[0]*drdz*dtdz + solDsDt[0]*dsdz*dtdz)
                                + solDr[0]*metricTerms2ndDer[15] + solDs[0]*metricTerms2ndDer[16]
                                + solDt[0]*metricTerms2ndDer[17];
      const su2double d2rudzdz  = solDrDr[1]*drdz*drdz + solDsDs[1]*dsdz*dsdz + solDtDt[1]*dtdz*dtdz
                                + 2.0*(solDrDs[1]*drdz*dsdz + solDrDt[1]*drdz*dtdz + solDsDt[1]*dsdz*dtdz)
                                + solDr[1]*metricTerms2ndDer[15] + solDs[1]*metricTerms2ndDer[16]
                                + solDt[1]*metricTerms2ndDer[17];
      const su2double d2rvdzdz  = solDrDr[2]*drdz*drdz + solDsDs[2]*dsdz*dsdz + solDtDt[2]*dtdz*dtdz
                                + 2.0*(solDrDs[2]*drdz*dsdz + solDrDt[2]*drdz*dtdz + solDsDt[2]*dsdz*dtdz)
                                + solDr[2]*metricTerms2ndDer[15] + solDs[2]*metricTerms2ndDer[16]
                                + solDt[2]*metricTerms2ndDer[17];
      const su2double d2rwdzdz  = solDrDr[3]*drdz*drdz + solDsDs[3]*dsdz*dsdz + solDtDt[3]*dtdz*dtdz
                                + 2.0*(solDrDs[3]*drdz*dsdz + solDrDt[3]*drdz*dtdz + solDsDt[3]*dsdz*dtdz)
                                + solDr[3]*metricTerms2ndDer[15] + solDs[3]*metricTerms2ndDer[16]
                                + solDt[3]*metricTerms2ndDer[17];
      const su2double d2rEdzdz  = solDrDr[4]*drdz*drdz + solDsDs[4]*dsdz*dsdz + solDtDt[4]*dtdz*dtdz
                                + 2.0*(solDrDs[4]*drdz*dsdz + solDrDt[4]*drdz*dtdz + solDsDt[4]*dsdz*dtdz)
                                + solDr[4]*metricTerms2ndDer[15] + solDs[4]*metricTerms2ndDer[16]
                                + solDt[4]*metricTerms2ndDer[17];

      const su2double d2rhodxdy = solDrDr[0]*drdx*drdy + solDsDs[0]*dsdx*dsdy + solDtDt[0]*dtdx*dtdy
                                + solDrDs[0]*(drdx*dsdy + dsdx*drdy) + solDrDt[0]*(drdx*dtdy + dtdx*drdy)
                                + solDsDt[0]*(dsdx*dtdy + dtdx*dsdy) + solDr[0]*metricTerms2ndDer[3]
                                + solDs[0]*metricTerms2ndDer[4] + solDt[0]*metricTerms2ndDer[5];
      const su2double d2rudxdy  = solDrDr[1]*drdx*drdy + solDsDs[1]*dsdx*dsdy + solDtDt[1]*dtdx*dtdy
                                + solDrDs[1]*(drdx*dsdy + dsdx*drdy) + solDrDt[1]*(drdx*dtdy + dtdx*drdy)
                                + solDsDt[1]*(dsdx*dtdy + dtdx*dsdy) + solDr[1]*metricTerms2ndDer[3]
                                + solDs[1]*metricTerms2ndDer[4] + solDt[1]*metricTerms2ndDer[5];
      const su2double d2rvdxdy  = solDrDr[2]*drdx*drdy + solDsDs[2]*dsdx*dsdy + solDtDt[2]*dtdx*dtdy
                                + solDrDs[2]*(drdx*dsdy + dsdx*drdy) + solDrDt[2]*(drdx*dtdy + dtdx*drdy)
                                + solDsDt[2]*(dsdx*dtdy + dtdx*dsdy) + solDr[2]*metricTerms2ndDer[3]
                                + solDs[2]*metricTerms2ndDer[4] + solDt[2]*metricTerms2ndDer[5];
      const su2double d2rwdxdy  = solDrDr[3]*drdx*drdy + solDsDs[3]*dsdx*dsdy + solDtDt[3]*dtdx*dtdy
                                + solDrDs[3]*(drdx*dsdy + dsdx*drdy) + solDrDt[3]*(drdx*dtdy + dtdx*drdy)
                                + solDsDt[3]*(dsdx*dtdy + dtdx*dsdy) + solDr[3]*metricTerms2ndDer[3]
                                + solDs[3]*metricTerms2ndDer[4] + solDt[3]*metricTerms2ndDer[5];

      const su2double d2rhodxdz = solDrDr[0]*drdx*drdz + solDsDs[0]*dsdx*dsdz + solDtDt[0]*dtdx*dtdz
                                + solDrDs[0]*(drdx*dsdz + dsdx*drdz) + solDrDt[0]*(drdx*dtdz + dtdx*drdz)
                                + solDsDt[0]*(dsdx*dtdz + dtdx*dsdz) + solDr[0]*metricTerms2ndDer[9]
                                + solDs[0]*metricTerms2ndDer[10] + solDt[0]*metricTerms2ndDer[11];
      const su2double d2rudxdz  = solDrDr[1]*drdx*drdz + solDsDs[1]*dsdx*dsdz + solDtDt[1]*dtdx*dtdz
                                + solDrDs[1]*(drdx*dsdz + dsdx*drdz) + solDrDt[1]*(drdx*dtdz + dtdx*drdz)
                                + solDsDt[1]*(dsdx*dtdz + dtdx*dsdz) + solDr[1]*metricTerms2ndDer[9]
                                + solDs[1]*metricTerms2ndDer[10] + solDt[1]*metricTerms2ndDer[11];
      const su2double d2rvdxdz  = solDrDr[2]*drdx*drdz + solDsDs[2]*dsdx*dsdz + solDtDt[2]*dtdx*dtdz
                                + solDrDs[2]*(drdx*dsdz + dsdx*drdz) + solDrDt[2]*(drdx*dtdz + dtdx*drdz)
                                + solDsDt[2]*(dsdx*dtdz + dtdx*dsdz) + solDr[2]*metricTerms2ndDer[9]
                                + solDs[2]*metricTerms2ndDer[10] + solDt[2]*metricTerms2ndDer[11];
      const su2double d2rwdxdz  = solDrDr[3]*drdx*drdz + solDsDs[3]*dsdx*dsdz + solDtDt[3]*dtdx*dtdz
                                + solDrDs[3]*(drdx*dsdz + dsdx*drdz) + solDrDt[3]*(drdx*dtdz + dtdx*drdz)
                                + solDsDt[3]*(dsdx*dtdz + dtdx*dsdz) + solDr[3]*metricTerms2ndDer[9]
                                + solDs[3]*metricTerms2ndDer[10] + solDt[3]*metricTerms2ndDer[11];

      const su2double d2rhodydz = solDrDr[0]*drdy*drdz + solDsDs[0]*dsdy*dsdz + solDtDt[0]*dtdy*dtdz
                                + solDrDs[0]*(drdy*dsdz + dsdy*drdz) + solDrDt[0]*(drdy*dtdz + dtdy*drdz)
                                + solDsDt[0]*(dsdy*dtdz + dtdy*dsdz) + solDr[0]*metricTerms2ndDer[12]
                                + solDs[0]*metricTerms2ndDer[13] + solDt[0]*metricTerms2ndDer[14];
      const su2double d2rudydz  = solDrDr[1]*drdy*drdz + solDsDs[1]*dsdy*dsdz + solDtDt[1]*dtdy*dtdz
                                + solDrDs[1]*(drdy*dsdz + dsdy*drdz) + solDrDt[1]*(drdy*dtdz + dtdy*drdz)
                                + solDsDt[1]*(dsdy*dtdz + dtdy*dsdz) + solDr[1]*metricTerms2ndDer[12]
                                + solDs[1]*metricTerms2ndDer[13] + solDt[1]*metricTerms2ndDer[14];
      const su2double d2rvdydz  = solDrDr[2]*drdy*drdz + solDsDs[2]*dsdy*dsdz + solDtDt[2]*dtdy*dtdz
                                + solDrDs[2]*(drdy*dsdz + dsdy*drdz) + solDrDt[2]*(drdy*dtdz + dtdy*drdz)
                                + solDsDt[2]*(dsdy*dtdz + dtdy*dsdz) + solDr[2]*metricTerms2ndDer[12]
                                + solDs[2]*metricTerms2ndDer[13] + solDt[2]*metricTerms2ndDer[14];
      const su2double d2rwdydz  = solDrDr[3]*drdy*drdz + solDsDs[3]*dsdy*dsdz + solDtDt[3]*dtdy*dtdz
                                + solDrDs[3]*(drdy*dsdz + dsdy*drdz) + solDrDt[3]*(drdy*dtdz + dtdy*drdz)
                                + solDsDt[3]*(dsdy*dtdz + dtdy*dsdz) + solDr[3]*metricTerms2ndDer[12]
                                + solDs[3]*metricTerms2ndDer[13] + solDt[3]*metricTerms2ndDer[14];

      /* Compute the Cartesian gradients of the pressure, velocity components,
         static energy and dynamic viscosity. */
      const su2double dpdx = gammaMinusOne*(drEdx + kinEnergy*drhodx
                           -                  u*drudx - v*drvdx - w*drwdx);
      const su2double dpdy = gammaMinusOne*(drEdy + kinEnergy*drhody
                           -                  u*drudy - v*drvdy - w*drwdy);
      const su2double dpdz = gammaMinusOne*(drEdz + kinEnergy*drhodz
                           -                  u*drudz - v*drvdz - w*drwdz);

      const su2double dudx = rhoInv*(drudx - u*drhodx);
      const su2double dudy = rhoInv*(drudy - u*drhody);
      const su2double dudz = rhoInv*(drudz - u*drhodz);

      const su2double dvdx = rhoInv*(drvdx - v*drhodx);
      const su2double dvdy = rhoInv*(drvdy - v*drhody);
      const su2double dvdz = rhoInv*(drvdz - v*drhodz);

      const su2double dwdx = rhoInv*(drwdx - w*drhodx);
      const su2double dwdy = rhoInv*(drwdy - w*drhody);
      const su2double dwdz = rhoInv*(drwdz - w*drhodz);

      const su2double dedx = rhoInv*(drEdx - totalEnergy*drhodx) - u*dudx - v*dvdx - w*dwdx;
      const su2double dedy = rhoInv*(drEdy - totalEnergy*drhody) - u*dudy - v*dvdy - w*dwdy;
      const su2double dedz = rhoInv*(drEdz - totalEnergy*drhodz) - u*dudz - v*dvdz - w*dwdz;

      const su2double dViscLamdx = cvInv*dedx*dViscLamdT;
      const su2double dViscLamdy = cvInv*dedy*dViscLamdT;
      const su2double dViscLamdz = cvInv*dedz*dViscLamdT;

      /*--- Compute the second derivatives of the velocity components. ---*/
      const su2double d2udxdx = rhoInv*(d2rudxdx - u*d2rhodxdx
                              +         2.0*rhoInv*drhodx*(u*drhodx - drudx));
      const su2double d2udydy = rhoInv*(d2rudydy - u*d2rhodydy
                              +         2.0*rhoInv*drhody*(u*drhody - drudy));
      const su2double d2udzdz = rhoInv*(d2rudzdz - u*d2rhodzdz
                              +         2.0*rhoInv*drhodz*(u*drhodz - drudz));
      const su2double d2udxdy = rhoInv*(d2rudxdy - u*d2rhodxdy
                              +         rhoInv*(drhodx*(u*drhody - drudy)
                              +                 drhody*(u*drhodx - drudx)));
      const su2double d2udxdz = rhoInv*(d2rudxdz - u*d2rhodxdz
                              +         rhoInv*(drhodx*(u*drhodz - drudz)
                              +                 drhodz*(u*drhodx - drudx)));
      const su2double d2udydz = rhoInv*(d2rudydz - u*d2rhodydz
                              +         rhoInv*(drhody*(u*drhodz - drudz)
                              +                 drhodz*(u*drhody - drudy)));

      const su2double d2vdxdx = rhoInv*(d2rvdxdx - v*d2rhodxdx
                              +         2.0*rhoInv*drhodx*(v*drhodx - drvdx));
      const su2double d2vdydy = rhoInv*(d2rvdydy - v*d2rhodydy
                              +         2.0*rhoInv*drhody*(v*drhody - drvdy));
      const su2double d2vdzdz = rhoInv*(d2rvdzdz - v*d2rhodzdz
                              +         2.0*rhoInv*drhodz*(v*drhodz - drvdz));
      const su2double d2vdxdy = rhoInv*(d2rvdxdy - v*d2rhodxdy
                              +         rhoInv*(drhodx*(v*drhody - drvdy)
                              +                 drhody*(v*drhodx - drvdx)));
      const su2double d2vdxdz = rhoInv*(d2rvdxdz - v*d2rhodxdz
                              +         rhoInv*(drhodx*(v*drhodz - drvdz)
                              +                 drhodz*(v*drhodx - drvdx)));
      const su2double d2vdydz = rhoInv*(d2rvdydz - v*d2rhodydz
                              +         rhoInv*(drhody*(v*drhodz - drvdz)
                              +                 drhodz*(v*drhody - drvdy)));

      const su2double d2wdxdx = rhoInv*(d2rwdxdx - w*d2rhodxdx
                              +         2.0*rhoInv*drhodx*(w*drhodx - drwdx));
      const su2double d2wdydy = rhoInv*(d2rwdydy - w*d2rhodydy
                              +         2.0*rhoInv*drhody*(w*drhody - drwdy));
      const su2double d2wdzdz = rhoInv*(d2rwdzdz - w*d2rhodzdz
                              +         2.0*rhoInv*drhodz*(w*drhodz - drwdz));
      const su2double d2wdxdy = rhoInv*(d2rwdxdy - w*d2rhodxdy
                              +         rhoInv*(drhodx*(w*drhody - drwdy)
                              +                 drhody*(w*drhodx - drwdx)));
      const su2double d2wdxdz = rhoInv*(d2rwdxdz - w*d2rhodxdz
                              +         rhoInv*(drhodx*(w*drhodz - drwdz)
                              +                 drhodz*(w*drhodx - drwdx)));
      const su2double d2wdydz = rhoInv*(d2rwdydz - w*d2rhodydz
                              +         rhoInv*(drhody*(w*drhodz - drwdz)
                              +                 drhodz*(w*drhody - drwdy)));

      /* Compute the second derivatives of the static energy. Note that this
         term appears in the heat flux and therefore only the pure second
         derivatives are needed. Hence, the cross-derivatives are omitted. */
      const su2double d2edxdx = rhoInv*(d2rEdxdx - totalEnergy*d2rhodxdx
                              +         2.0*rhoInv*drhodx*(totalEnergy*drhodx - drEdx))
                              -         u*d2udxdx - dudx*dudx - v*d2vdxdx - dvdx*dvdx
                              -         w*d2wdxdx - dwdx*dwdx;
      const su2double d2edydy = rhoInv*(d2rEdydy - totalEnergy*d2rhodydy
                              +         2.0*rhoInv*drhody*(totalEnergy*drhody - drEdy))
                              -         u*d2udydy - dudy*dudy - v*d2vdydy - dvdy*dvdy
                              -         w*d2wdydy - dwdy*dwdy;
      const su2double d2edzdz = rhoInv*(d2rEdzdz - totalEnergy*d2rhodzdz
                              +         2.0*rhoInv*drhodz*(totalEnergy*drhodz - drEdz))
                              -         u*d2udzdz - dudz*dudz - v*d2vdzdz - dvdz*dvdz
                              -         w*d2wdzdz - dwdz*dwdz;

      /*--- If an SGS model is used the eddy viscosity and its spatial
            derivatives must be computed. ---*/
      su2double viscosityTurb = 0.0;
      su2double dViscTurbdx = 0.0, dViscTurbdy = 0.0, dViscTurbdz = 0.0;

      if( sgsModelUsed ) {
        const su2double dist = elem->wallDistance[i];
        viscosityTurb = sgsModel->ComputeEddyViscosity3D(rho, dudx, dudy, dudz,
                                                          dvdx, dvdy, dvdz, dwdx,
                                                          dwdy, dwdz, lenScale, dist);

        sgsModel->ComputeGradEddyViscosity3D(rho, drhodx, drhody, drhodz, dudx, dudy,
                                              dudz, dvdx, dvdy, dvdz, dwdx, dwdy, dwdz,
                                              d2udxdx, d2udydy, d2udzdz, d2udxdy,
                                              d2udxdz, d2udydz, d2vdxdx, d2vdydy,
                                              d2vdzdz, d2vdxdy, d2vdxdz, d2vdydz,
                                              d2wdxdx, d2wdydy, d2wdzdz, d2wdxdy,
                                              d2wdxdz, d2wdydz, lenScale, dist,
                                              dViscTurbdx, dViscTurbdy, dViscTurbdz);
      }

      /*--- Compute the total viscosity, the total heat conductivity and their
            gradients. Note that the heat conductivity is divided by the Cv,
            because gradients of internal energy are computed and not temperature. ---*/
      const su2double viscosity = viscosityLam + viscosityTurb;
      const su2double kOverCv = viscosityLam *factHeatFluxLam
                              + viscosityTurb*factHeatFluxTurb;

      const su2double dViscDx = dViscLamdx + dViscTurbdx;
      const su2double dViscDy = dViscLamdy + dViscTurbdy;
      const su2double dViscDz = dViscLamdz + dViscTurbdz;

      const su2double dkOverCvdx = dViscLamdx *factHeatFluxLam
                                 + dViscTurbdx*factHeatFluxTurb;
      const su2double dkOverCvdy = dViscLamdy *factHeatFluxLam
                                 + dViscTurbdy*factHeatFluxTurb;
      const su2double dkOverCvdz = dViscLamdz *factHeatFluxLam
                                 + dViscTurbdz*factHeatFluxTurb;

      /* Abbreviations, which make it easier to compute the divergence term. */
      const su2double abv1 = drudx + drvdy + drwdz;
      const su2double abv2 = u*drhodx + v*drhody + w*drhodz;
      const su2double abv3 = u*(drEdx + dpdx) + v*(drEdy + dpdy) + w*(drEdz + dpdz);
      const su2double abv4 = dudx + dvdy + dwdz;

      /*--- Compute the divergence of the grid velocity.
            SET TO ZERO FOR NOW. THIS IS NOT CORRECT!!!!. ---*/
      const su2double divGridVel = 0.0;

      /* Set the pointer to store the divergence terms for this integration
         point and compute these terms, multiplied by the integration weight
         and Jacobian. */
      const su2double weightJac = weights[i]*jac;
      su2double *divFluxInt     = divFlux + offInt;

      divFluxInt[0] = weightJac*(abv1 - rho*divGridVel - gridVel[0]*drhodx
                    -            gridVel[1]*drhody - gridVel[2]*drhodz);
      divFluxInt[1] = weightJac*(dpdx + u*(abv1-abv2) - lambdaOverMu*abv4*dViscDx
                    +            u*drudx + v*drudy + w*drudz
                    -            lambdaOverMu*viscosity*(d2udxdx + d2vdxdy + d2wdxdz)
                    -            viscosity*(2.0*d2udxdx + d2udydy + d2vdxdy + d2udzdz + d2wdxdz)
                    -            2.0*dViscDx*dudx - dViscDy*(dudy+dvdx) - dViscDz*(dudz+dwdx)
                    -            ru*divGridVel
                    -            gridVel[0]*drudx - gridVel[1]*drudy - gridVel[2]*drudz);
      divFluxInt[2] = weightJac*(dpdy + v*(abv1-abv2) - lambdaOverMu*abv4*dViscDy
                    +            u*drvdx + v*drvdy + w*drvdz
                    -            lambdaOverMu*viscosity*(d2udxdy + d2vdydy + d2wdydz)
                    -            viscosity*(d2udxdy + d2vdxdx + 2.0*d2vdydy + d2vdzdz + d2wdydz)
                    -            dViscDx*(dudy + dvdx) - 2.0*dViscDy*dvdy - dViscDz*(dvdz+dwdy)
                    -            rv*divGridVel
                    -            gridVel[0]*drvdx - gridVel[1]*drvdy - gridVel[2]*drvdz);
      divFluxInt[3] = weightJac*(dpdz + w*(abv1-abv2) - lambdaOverMu*abv4*dViscDz
                    +            u*drwdx + v*drwdy + w*drwdz
                    -            lambdaOverMu*viscosity*(d2udxdz + d2vdydz + d2wdzdz)
                    -            viscosity*(d2udxdz + d2wdxdx + d2vdydz + d2wdydy + 2.0*d2wdzdz)
                    -            dViscDx*(dudz+dwdx) - dViscDy*(dvdz+dwdy) - 2.0*dViscDz*dwdz
                    -            rw*divGridVel
                    -            gridVel[0]*drwdx - gridVel[1]*drwdy - gridVel[2]*drwdz);
      divFluxInt[4] = weightJac*(abv3 + htot*(abv1 - abv2)
                    -            abv4*lambdaOverMu*(viscosity*abv4 + u*dViscDx + v*dViscDy + w*dViscDz)
                    -            dkOverCvdx*dedx - dkOverCvdy*dedy - dkOverCvdz*dedz
                    -            kOverCv*(d2edxdx + d2edydy + d2edzdz)
                    -            (viscosity*dudx + u*dViscDx)*2.0*dudx
                    -            (viscosity*dvdy + v*dViscDy)*2.0*dvdy
                    -            (viscosity*dwdz + w*dViscDz)*2.0*dwdz
                    -            (viscosity*dudy + u*dViscDy + viscosity*dvdx + v*dViscDx)*(dudy + dvdx)
                    -            (viscosity*dudz + u*dViscDz + viscosity*dwdx + w*dViscDx)*(dudz + dwdx)
                    -            (viscosity*dvdz + v*dViscDz + viscosity*dwdy + w*dViscDy)*(dvdz + dwdy)
                    -            viscosity*u*(d2udxdx+d2udydy+d2udzdz + (1.0+lambdaOverMu)*(d2udxdx+d2vdxdy+d2wdxdz))
                    -            viscosity*v*(d2vdxdx+d2vdydy+d2vdzdz + (1.0+lambdaOverMu)*(d2udxdy+d2vdydy+d2wdydz))
                    -            viscosity*w*(d2wdxdx+d2wdydy+d2wdzdz + (1.0+lambdaOverMu)*(d2udxdz+d2vdydz+d2wdzdz))
                    -            rE*divGridVel
                    -            gridVel[0]*drEdx - gridVel[1]*drEdy - gridVel[2]*drEdz);

      /* Add the body force to the flux divergence for the momentum and energy
         equation. Note that the source terms are multiplied with minus the
         integration weight in order to be consistent with the formulation of
         the residual. Also note that for the energy source term the absolute
         velocity must be taken and not the relative. */
      divFluxInt[1] -= weightJac*bodyForceX;
      divFluxInt[2] -= weightJac*bodyForceY;
      divFluxInt[3] -= weightJac*bodyForceZ;
      divFluxInt[4] -= weightJac*(u*bodyForceX + v*bodyForceY + w*bodyForceZ);
    }
  }

  /*--------------------------------------------------------------------------*/
  /*--- Add the source terms of the manufactured solution to the divergence---*/
  /*--- of the fluxes, if a manufactured solution is used.                 ---*/
  /*--------------------------------------------------------------------------*/

  if( verificationSolution ) {
    if( verificationSolution->IsManufacturedSolution() ) {

      /*--- Loop over the number of entities that are treated simultaneously. */
      for(unsigned short simul=0; simul<nSimul; ++simul) {

        /*--- Loop over the integration points of the element. ---*/
        for(unsigned short i=0; i<nInt; ++i) {

          /* Set the pointers for this integration point. */
          const unsigned short offInt  = i*nPad + simul*nVar;
          su2double       *divFluxInt = divFlux + offInt;

          /* Set the pointer to the coordinates in this integration point.
             THIS IS A TEMPORARY IMPLEMENTATION. WHEN AN ACTUAL MOTION IS SPECIFIED,
             THE DATA FOR THIS DOF FOR THE CURRENT TIME INTEGRATION POINT MUST
             BE TAKEN. */
          const su2double *coor = elem->coorIntegrationPoints.data() + i*nDim;

          /* Easier storage of the metric terms in this integration point.
             THIS IS A TEMPORARY IMPLEMENTATION. WHEN AN ACTUAL MOTION IS SPECIFIED,
             THE DATA FOR THIS DOF FOR THE CURRENT TIME INTEGRATION POINT MUST
             BE TAKEN. */
          const su2double *metricTerms = elem->metricTerms.data() + i*nMetricPerPoint;
          const su2double weightJac    = weights[i]*metricTerms[0];

          /* Compute the source terms of the manufactured solution.
             THIS IS A TEMPORARY IMPLEMENTATION. FOR AN ACTUAL TIME ACCURATE
             SIMULATION THE CORRECT TIME MUST BE GIVEN TO THIS FUNCTION. */
          su2double sourceMan[5];
          verificationSolution->GetMMSSourceTerm(coor, 0.0, sourceMan);

          /* Add the source terms to the flux divergence. Note that the source
             terms are multiplied with minus the integration weight in order
             to be consistent with the formulation of the residual. */
          divFluxInt[0] -= weightJac*sourceMan[0];
          divFluxInt[1] -= weightJac*sourceMan[1];
          divFluxInt[2] -= weightJac*sourceMan[2];
          divFluxInt[3] -= weightJac*sourceMan[3];
          divFluxInt[4] -= weightJac*sourceMan[4];
        }
      }
    }
  }

  /*--------------------------------------------------------------------------*/
  /*--- Compute the residual in the DOFs, which is the matrix product of   ---*/
  /*--- basisFunctionsIntTrans and divFlux.                                ---*/
  /*--------------------------------------------------------------------------*/

  blasFunctions->Gemm(nDOFs, nPad, nInt, basisFunctionsIntTrans, divFlux, res, config);
}

void CFEMDGNSSolver::ShockCapturingDG(CConfig             *config,
                                          const unsigned long elemBeg,
                                          const unsigned long elemEnd,
                                          su2double           *workArray) {
  SU2_ZONE_SCOPED

  /*--- Run shock capturing algorithm ---*/
  switch( config->GetKindFEMDGShock() ) {
    case FemShockCapturingDg::NONE:
      break;
    case FemShockCapturingDg::PERSSON:
      ShockCapturingDGPersson(elemBeg, elemEnd, workArray);
      break;
  }

}
void CFEMDGNSSolver::ShockCapturingDGPersson(const unsigned long elemBeg,
                                                  const unsigned long elemEnd,
                                                  su2double           *workArray) {
  SU2_ZONE_SCOPED

  /*--- Dummy variable for storing shock sensor value temporarily ---*/
  su2double sensorVal, sensorLowerBound, machNorm, machMax;
  su2double densityInv, velocity2, staticEnergy, soundSpeed2, velocity2Rel;

  bool shockExist;
  unsigned short nDOFsPm1;       // Number of DOFs up to polynomial degree p-1

  /*--- Loop over the given range of elements to sense the shock. If shock exists,
        add artificial viscosity for DG FEM formulation to the residual.  ---*/
  for(unsigned long l=elemBeg; l<elemEnd; ++l) {

    /* Get the data from the corresponding standard element. */
    const unsigned short ind          = volElem[l].indStandardElement;
    const unsigned short nDOFs        = volElem[l].nDOFsSol;
    const unsigned short vtkTypeElem = volElem[l].vtkType;
    const unsigned short nPoly        = standardElementsSol[ind].GetNPoly();
    const su2double *matVanderInv     = standardElementsSol[ind].GetMatVandermondeInv();

    /*----------------------------------------------------------------------------*/
    /*--- Step 1: Calculate the number of DOFs up to polynomial degree p-1.    ---*/
    /*----------------------------------------------------------------------------*/

    nDOFsPm1 = 0;
    switch( vtkTypeElem ) {
      case TRIANGLE:
        nDOFsPm1 = nPoly*(nPoly+1)/2;
        break;
      case QUADRILATERAL:
        nDOFsPm1 = nPoly*nPoly;
        break;
      case TETRAHEDRON:
        nDOFsPm1 = nPoly*(nPoly+1)*(nPoly+2)/6;
        break;
      case PYRAMID:
        nDOFsPm1 = nPoly*(nPoly+1)*(2*nPoly+1)/6;
        break;
      case PRISM:
        nDOFsPm1 = nPoly*nPoly*(nPoly+1)/2;
        break;
      case HEXAHEDRON:
        nDOFsPm1 = nPoly*nPoly*nPoly;
        break;
    }

    /*---------------------------------------------------------------------*/
    /*--- Step 2: Calculate the shock sensor value for this element.    ---*/
    /*---------------------------------------------------------------------*/

    /* Initialize dummy variable for this volume element */
    sensorVal = 0;
    machMax = -1;
    shockExist = false;
    sensorLowerBound = 1.e15;

    /* Easier storage of the solution variables for this element. */
    const unsigned short timeLevel = volElem[l].timeLevel;
    const su2double *solDOFs = vecWorkSolDOFs[timeLevel].data()
                             + nVar*volElem[l].offsetDOFsSolThisTimeLevel;

    /* Temporary storage of mach number for DOFs in this element. */
    su2double *machSolDOFs = workArray;
    su2double *vecTemp     = machSolDOFs + nDOFs;

    /* Calculate primitive variables and mach number for DOFs in this element.
       Also, track the maximum mach number in this element. */
    for(unsigned short iInd=0; iInd<nDOFs; ++iInd) {

      const su2double *sol     = solDOFs + iInd*nVar;
      const su2double *gridVel = volElem[l].gridVelocitiesSolDOFs.data() + iInd*nDim;
      densityInv = 1.0/sol[0];
      velocity2 = 0.0;
      velocity2Rel = 0.0;
      for(unsigned short iDim=1; iDim<=nDim; ++iDim) {
        const su2double vel    = sol[iDim]*densityInv;
        const su2double velRel = vel - gridVel[iDim-1];
        velocity2    += vel*vel;
        velocity2Rel += velRel*velRel;
      }

      staticEnergy = sol[nDim+1]*densityInv - 0.5*velocity2;

      fluidModel->SetTDStateRhoe(sol[0], staticEnergy);
      soundSpeed2 = fluidModel->GetSoundSpeed2();
      machSolDOFs[iInd] = sqrt( velocity2Rel/soundSpeed2 );
      machMax = max(machSolDOFs[iInd],machMax);
    }

    /* Change the solution coefficients to modal form from nodal form */
    for(unsigned short i=0; i<nDOFs; ++i) {
      vecTemp[i] = 0.0;
      for (unsigned short j=0; j<nDOFs; ++j)
        vecTemp[i] += matVanderInv[i+j*nDOFs]*machSolDOFs[j];
    }

    /* Get the L2 norm of solution coefficients for the highest polynomial order. */
    for(unsigned short i=nDOFsPm1; i<nDOFs; ++i) {
        sensorVal += vecTemp[i]*vecTemp[i];
    }

    /* If the maximum mach number is greater than 1.0, try to calculate the shockSensorValue.
       Otherwise, assign default value. */
    if ( machMax > 1.0) {
      // !!!!!Threshold value for sensorVal should be further investigated
      if(sensorVal > 1.e-15) {
        machNorm = 0.0;

        /*--- Get L2 norm square of vecTemp ---*/
        for (unsigned short i=0; i<nDOFs; ++i) {
          machNorm += vecTemp[i]*vecTemp[i];
        }
        if (machNorm < 1.e-15) {
          // This should not happen
          volElem[l].shockSensorValue = 1000.0;
        }
        else {
          volElem[l].shockSensorValue = log(sensorVal/machNorm);
          shockExist = true;
        }
      }
      else {
        // There is no shock in this element
        volElem[l].shockSensorValue = -1000.0;
      }
    }
    else {
      volElem[l].shockSensorValue = -1000.0;
    }

    /*---------------------------------------------------------------------*/
    /*--- Step 3: Determine artificial viscosity for this element.      ---*/
    /*---------------------------------------------------------------------*/
    if (shockExist) {
      // Following if-else clause is purely empirical from NACA0012 case.
      // Need to develop thorough method for general problems.
      switch ( nPoly ) {
        case 1:  sensorLowerBound =  -6.0; break;
        case 2:  sensorLowerBound = -12.0; break;
        case 3:  sensorLowerBound = -12.0; break;
        case 4:  sensorLowerBound = -17.0; break;
        default: sensorLowerBound = -17.0; break;
      }

      // Assign artificial viscosity based on shockSensorValue
      if ( volElem[l].shockSensorValue > sensorLowerBound ) {
        // Following value is initial guess.
        volElem[l].shockArtificialViscosity = 1.e-10;
      }
      else {
        volElem[l].shockArtificialViscosity = 0.0;
      }
    }
    else {
      volElem[l].shockArtificialViscosity = 0.0;
    }
  }
}

void CFEMDGNSSolver::VolumeResidual(CConfig             *config,
                                       const unsigned long elemBeg,
                                       const unsigned long elemEnd,
                                       su2double           *workArray) {
  SU2_ZONE_SCOPED

  /*--- Determine whether a body force term is present. ---*/
  bool bodyForce = config->GetBodyForce();
  const su2double *bodyForceVector = bodyForce ? config->GetBodyForceVector() : nullptr;

  /*--- Get the physical time if necessary. ---*/
  su2double time = 0.0;
  if (config->GetTimeMarching() != TimeMarching::STEADY) time = config->GetPhysicalTime();

  /* Constant factor present in the heat flux vector. */
  const su2double factHeatFluxLam  = gamma/prandtlLam;
  const su2double factHeatFluxTurb = gamma/prandtlTurb;

  /* Determine the number of elements that are treated simultaneously
     in the matrix products to obtain good gemm performance. */
  const unsigned short nPadInput  = config->GetSizeMatMulPadding();
  const unsigned short nElemSimul = nPadInput/nVar;

  /* Determine the minimum padded size in the matrix multiplications, which
     corresponds to 64 byte alignment. */
  const unsigned short nPadMin = 64/sizeof(passivedouble);

  /* Store the number of metric points per integration point, which depends
     on the number of dimensions. */
  const unsigned short nMetricPerPoint = nDim*nDim + 1;

  /*--- Loop over the given element range to compute the contribution of the
        volume integral in the DG FEM formulation to the residual. Multiple
        elements are treated simultaneously to improve the performance
        of the matrix multiplications. As a consequence, the update of the
        counter l happens at the end of this loop section. ---*/
  for(unsigned long l=elemBeg; l<elemEnd;) {

    /* Determine the end index for this chunk of elements and the padded
       N value in the gemm computations. */
    unsigned long lEnd;
    unsigned short ind, llEnd, nPad;

    MetaDataChunkOfElem(volElem, l, elemEnd, nElemSimul, nPadMin, lEnd, ind, llEnd, nPad);

    /* Get the required data from the corresponding standard element. */
    const unsigned short nInt            = standardElementsSol[ind].GetNIntegration();
    const unsigned short nDOFs           = volElem[l].nDOFsSol;
    const su2double *matBasisInt         = standardElementsSol[ind].GetMatBasisFunctionsIntegration();
    const su2double *matDerBasisIntTrans = standardElementsSol[ind].GetDerMatBasisFunctionsIntTrans();
    const su2double *matBasisIntTrans    = standardElementsSol[ind].GetBasisFunctionsIntegrationTrans();
    const su2double *weights             = standardElementsSol[ind].GetWeightsIntegration();

    unsigned short nPoly = standardElementsSol[ind].GetNPoly();
    if(nPoly == 0) nPoly = 1;

    /*--- Set the pointers for the local arrays. ---*/
    su2double *solDOFs       = workArray;
    su2double *sources       = solDOFs       + nDOFs*nPad;
    su2double *solAndGradInt = sources       + nInt *nPad;
    su2double *fluxes        = solAndGradInt + nInt *nPad*(nDim+1);

    /*------------------------------------------------------------------------*/
    /*--- Step 1: Determine the solution variables and their gradients     ---*/
    /*---         w.r.t. the parametric coordinates in the integration     ---*/
    /*---         points of the element.                                   ---*/
    /*------------------------------------------------------------------------*/

    /* Copy the solution of the DOFs into solDOFs for this chunk of elements. */
    for(unsigned short ll=0; ll<llEnd; ++ll) {

      /* Easier storage of the solution variables for this element. */
      const unsigned long lInd = l + ll;
      const unsigned short timeLevel = volElem[lInd].timeLevel;
      const su2double *solDOFsElem = vecWorkSolDOFs[timeLevel].data()
                                   + nVar*volElem[lInd].offsetDOFsSolThisTimeLevel;

      /* Loop over the DOFs and copy the data. */
      const unsigned short llNVar = ll*nVar;
      for(unsigned short i=0; i<nDOFs; ++i)
        for(unsigned short mm=0; mm<nVar; ++mm)
          solDOFs[i*nPad+llNVar+mm] = solDOFsElem[i*nVar+mm];
    }

    /* Call the general function to carry out the matrix product to determine
       the solution and gradients in the integration points of the chunk
       of elements. */
    blasFunctions->Gemm(nInt*(nDim+1), nPad, nDOFs, matBasisInt, solDOFs, solAndGradInt, config);

    /*------------------------------------------------------------------------*/
    /*--- Step 2: Compute the total fluxes (inviscid fluxes minus the      ---*/
    /*---         viscous fluxes), multiplied by minus the integration     ---*/
    /*---         weight, in the integration points.                       ---*/
    /*------------------------------------------------------------------------*/

    /* Determine the offset between the solution variables and the r-derivatives,
       which is also the offset between the r- and s-derivatives and the offset
       between s- and t-derivatives. */
    const unsigned short offDeriv = nPad*nInt;

    /* Make a distinction between two and three space dimensions
        in order to have the most efficient code. */
    switch( nDim ) {

      case 2: {

        /* 2D simulation. Loop over the chunk of elements and loop over the
           integration points of the elements to compute the fluxes. */
        for(unsigned short ll=0; ll<llEnd; ++ll) {
          const unsigned short llNVar = ll*nVar;
          const unsigned long  lInd   = l + ll;

          for(unsigned short i=0; i<nInt; ++i) {
            const unsigned short iNPad = i*nPad;

            /* Easier storage of the metric terms and grid velocities in this
               integration point and compute the inverse of the Jacobian. */
            const su2double *metricTerms = volElem[lInd].metricTerms.data()
                                         + i*nMetricPerPoint;
            const su2double *gridVel     = volElem[lInd].gridVelocities.data() + i*nDim;
            const su2double jac          = metricTerms[0];
            const su2double jacInv       = 1.0/jac;

            /* Compute the true metric terms in this integration point. */
            const su2double drdx = jacInv*metricTerms[1];
            const su2double drdy = jacInv*metricTerms[2];

            const su2double dsdx = jacInv*metricTerms[3];
            const su2double dsdy = jacInv*metricTerms[4];

            /* Compute the metric terms multiplied by minus the integration weight.
               The minus sign comes from the integration by parts in the weak
               formulation. */
            const su2double wDrdx = -weights[i]*metricTerms[1];
            const su2double wDrdy = -weights[i]*metricTerms[2];

            const su2double wDsdx = -weights[i]*metricTerms[3];
            const su2double wDsdy = -weights[i]*metricTerms[4];

            /* Easier storage of the location where the solution data of this
               integration point starts. */
            const su2double *sol    = solAndGradInt + iNPad + llNVar;
            const su2double *dSolDr = sol    + offDeriv;
            const su2double *dSolDs = dSolDr + offDeriv;

            /*--- Compute the Cartesian gradients of the independent solution
                  variables from the gradients in parametric coordinates and the
                  metric terms in this integration point. ---*/
            const su2double dRhoDx  = dSolDr[0]*drdx + dSolDs[0]*dsdx;
            const su2double dRhoUDx = dSolDr[1]*drdx + dSolDs[1]*dsdx;
            const su2double dRhoVDx = dSolDr[2]*drdx + dSolDs[2]*dsdx;
            const su2double dRhoEDx = dSolDr[3]*drdx + dSolDs[3]*dsdx;

            const su2double dRhoDy  = dSolDr[0]*drdy + dSolDs[0]*dsdy;
            const su2double dRhoUDy = dSolDr[1]*drdy + dSolDs[1]*dsdy;
            const su2double dRhoVDy = dSolDr[2]*drdy + dSolDs[2]*dsdy;
            const su2double dRhoEDy = dSolDr[3]*drdy + dSolDs[3]*dsdy;

            /*--- Compute the velocities and static energy in this integration point. ---*/
            const su2double rhoInv       = 1.0/sol[0];
            const su2double u            = sol[1]*rhoInv;
            const su2double v            = sol[2]*rhoInv;
            const su2double totalEnergy  = sol[3]*rhoInv;
            const su2double staticEnergy = totalEnergy - 0.5*(u*u + v*v);

            /*--- Compute the Cartesian gradients of the velocities and static energy
                  in this integration point and also the divergence of the velocity. ---*/
            const su2double dudx = rhoInv*(dRhoUDx - u*dRhoDx);
            const su2double dudy = rhoInv*(dRhoUDy - u*dRhoDy);

            const su2double dvdx = rhoInv*(dRhoVDx - v*dRhoDx);
            const su2double dvdy = rhoInv*(dRhoVDy - v*dRhoDy);

            const su2double dStaticEnergyDx = rhoInv*(dRhoEDx - totalEnergy*dRhoDx)
                                            - u*dudx - v*dvdx;
            const su2double dStaticEnergyDy = rhoInv*(dRhoEDy - totalEnergy*dRhoDy)
                                            - u*dudy - v*dvdy;

            const su2double divVel = dudx + dvdy;

            /*--- Compute the pressure and the laminar viscosity. ---*/
            fluidModel->SetTDStateRhoe(sol[0], staticEnergy);
            const su2double pressure     = fluidModel->GetPressure();
            const su2double viscosityLam = fluidModel->GetLaminarViscosity();

            /*--- If an SGS model is used the eddy viscosity must be computed. ---*/
            su2double viscosityTurb = 0.0;
            if( sgsModelUsed ) {
              const su2double lenScale = volElem[lInd].lenScale/nPoly;
              viscosityTurb = sgsModel->ComputeEddyViscosity2D(sol[0], dudx, dudy,
                                                                dvdx, dvdy, lenScale,
                                                                volElem[lInd].wallDistance[i]);
            }

            /* Compute the total viscosity and heat conductivity. Note that the heat
               conductivity is divided by the Cv, because gradients of internal energy
               are computed and not temperature. */
            const su2double viscosity = viscosityLam + viscosityTurb;
            const su2double kOverCv = viscosityLam *factHeatFluxLam
                                    + viscosityTurb*factHeatFluxTurb;

            /*--- Set the value of the second viscosity and compute the divergence
                  term in the viscous normal stresses. ---*/
            const su2double lambda     = -TWO3*viscosity;
            const su2double lamDivTerm =  lambda*divVel;

            /*--- Compute the viscous stress tensor and minus the heatflux vector. ---*/
            const su2double tauxx = 2.0*viscosity*dudx + lamDivTerm;
            const su2double tauyy = 2.0*viscosity*dvdy + lamDivTerm;
            const su2double tauxy = viscosity*(dudy + dvdx);

            const su2double qx = kOverCv*dStaticEnergyDx;
            const su2double qy = kOverCv*dStaticEnergyDy;

            /* Compute the relative velocities w.r.t. the grid. */
            const su2double uRel = u - gridVel[0];
            const su2double vRel = v - gridVel[1];

            /* Compute the viscous normal stress minus the pressure. */
            const su2double tauxxMP = tauxx - pressure;
            const su2double tauyyMP = tauyy - pressure;

            /* Set the pointer for the fluxes in this integration point. */
            su2double *flux = fluxes + nDim*iNPad + llNVar;

            /*--- Fluxes in r-direction. */
            const su2double ur = uRel*wDrdx + vRel*wDrdy;

            flux[0] = sol[0]*ur;
            flux[1] = sol[1]*ur - tauxxMP*wDrdx - tauxy*wDrdy;
            flux[2] = sol[2]*ur - tauxy*wDrdx - tauyyMP*wDrdy;
            flux[3] = sol[3]*ur - (u*tauxxMP + v*tauxy + qx)*wDrdx
                                - (u*tauxy + v*tauyyMP + qy)*wDrdy;

            /*--- Fluxes in s-direction. */
            flux = flux + nPad;
            const su2double us = uRel*wDsdx + vRel*wDsdy;

            flux[0] = sol[0]*us;
            flux[1] = sol[1]*us - tauxxMP*wDsdx - tauxy*wDsdy;
            flux[2] = sol[2]*us - tauxy*wDsdx - tauyyMP*wDsdy;
            flux[3] = sol[3]*us - (u*tauxxMP + v*tauxy + qx)*wDsdx
                                - (u*tauxy + v*tauyyMP + qy)*wDsdy;

            /*--- If needed, compute the body forces in this integration point.
                  Note that the source terms are multiplied with minus the
                  integration weight in order to be consistent with the
                  formulation of the residual. Note that for the energy source
                  term the absolute velocity must be taken and not the
                  relative. ---*/
            if( bodyForce ) {
              su2double *source         = sources + iNPad + llNVar;
              const su2double weightJac = weights[i]*jac;

              source[0] =  0.0;
              source[1] = -weightJac*bodyForceVector[0];
              source[2] = -weightJac*bodyForceVector[1];
              source[3] = -weightJac*(u*bodyForceVector[0] + v*bodyForceVector[1]);
            }
          }
        }

        break;
      }

      /*----------------------------------------------------------------------*/

      case 3: {

        /* 3D simulation. Loop over the chunk of elements and loop over the
           integration points of the elements to compute the fluxes. */
        for(unsigned short ll=0; ll<llEnd; ++ll) {
          const unsigned short llNVar = ll*nVar;
          const unsigned long  lInd   = l + ll;

          for(unsigned short i=0; i<nInt; ++i) {
            const unsigned short iNPad = i*nPad;

            /* Easier storage of the metric terms and grid velocities in this
               integration point and compute the inverse of the Jacobian. */
            const su2double *metricTerms = volElem[lInd].metricTerms.data()
                                         + i*nMetricPerPoint;
            const su2double *gridVel     = volElem[lInd].gridVelocities.data() + i*nDim;
            const su2double jac          = metricTerms[0];
            const su2double jacInv       = 1.0/jac;

            /* Compute the true metric terms in this integration point. */
            const su2double drdx = jacInv*metricTerms[1];
            const su2double drdy = jacInv*metricTerms[2];
            const su2double drdz = jacInv*metricTerms[3];

            const su2double dsdx = jacInv*metricTerms[4];
            const su2double dsdy = jacInv*metricTerms[5];
            const su2double dsdz = jacInv*metricTerms[6];

            const su2double dtdx = jacInv*metricTerms[7];
            const su2double dtdy = jacInv*metricTerms[8];
            const su2double dtdz = jacInv*metricTerms[9];

            /* Compute the metric terms multiplied by minus the integration weight.
               The minus sign comes from the integration by parts in the weak
               formulation. */
            const su2double wDrdx = -weights[i]*metricTerms[1];
            const su2double wDrdy = -weights[i]*metricTerms[2];
            const su2double wDrdz = -weights[i]*metricTerms[3];

            const su2double wDsdx = -weights[i]*metricTerms[4];
            const su2double wDsdy = -weights[i]*metricTerms[5];
            const su2double wDsdz = -weights[i]*metricTerms[6];

            const su2double wDtdx = -weights[i]*metricTerms[7];
            const su2double wDtdy = -weights[i]*metricTerms[8];
            const su2double wDtdz = -weights[i]*metricTerms[9];

            /* Easier storage of the location where the solution data of this
               integration point starts. */
            const su2double *sol    = solAndGradInt + iNPad + llNVar;
            const su2double *dSolDr = sol    + offDeriv;
            const su2double *dSolDs = dSolDr + offDeriv;
            const su2double *dSolDt = dSolDs + offDeriv;

            /*--- Compute the Cartesian gradients of the independent solution
                  variables from the gradients in parametric coordinates and the
                  metric terms in this integration point. ---*/
            const su2double dRhoDx  = dSolDr[0]*drdx + dSolDs[0]*dsdx + dSolDt[0]*dtdx;
            const su2double dRhoUDx = dSolDr[1]*drdx + dSolDs[1]*dsdx + dSolDt[1]*dtdx;
            const su2double dRhoVDx = dSolDr[2]*drdx + dSolDs[2]*dsdx + dSolDt[2]*dtdx;
            const su2double dRhoWDx = dSolDr[3]*drdx + dSolDs[3]*dsdx + dSolDt[3]*dtdx;
            const su2double dRhoEDx = dSolDr[4]*drdx + dSolDs[4]*dsdx + dSolDt[4]*dtdx;

            const su2double dRhoDy  = dSolDr[0]*drdy + dSolDs[0]*dsdy + dSolDt[0]*dtdy;
            const su2double dRhoUDy = dSolDr[1]*drdy + dSolDs[1]*dsdy + dSolDt[1]*dtdy;
            const su2double dRhoVDy = dSolDr[2]*drdy + dSolDs[2]*dsdy + dSolDt[2]*dtdy;
            const su2double dRhoWDy = dSolDr[3]*drdy + dSolDs[3]*dsdy + dSolDt[3]*dtdy;
            const su2double dRhoEDy = dSolDr[4]*drdy + dSolDs[4]*dsdy + dSolDt[4]*dtdy;

            const su2double dRhoDz  = dSolDr[0]*drdz + dSolDs[0]*dsdz + dSolDt[0]*dtdz;
            const su2double dRhoUDz = dSolDr[1]*drdz + dSolDs[1]*dsdz + dSolDt[1]*dtdz;
            const su2double dRhoVDz = dSolDr[2]*drdz + dSolDs[2]*dsdz + dSolDt[2]*dtdz;
            const su2double dRhoWDz = dSolDr[3]*drdz + dSolDs[3]*dsdz + dSolDt[3]*dtdz;
            const su2double dRhoEDz = dSolDr[4]*drdz + dSolDs[4]*dsdz + dSolDt[4]*dtdz;

            /*--- Compute the velocities and static energy in this integration point. ---*/
            const su2double rhoInv       = 1.0/sol[0];
            const su2double u            = sol[1]*rhoInv;
            const su2double v            = sol[2]*rhoInv;
            const su2double w            = sol[3]*rhoInv;
            const su2double totalEnergy  = sol[4]*rhoInv;
            const su2double staticEnergy = totalEnergy - 0.5*(u*u + v*v + w*w);

            /*--- Compute the Cartesian gradients of the velocities and static energy
                  in this integration point and also the divergence of the velocity. ---*/
            const su2double dudx = rhoInv*(dRhoUDx - u*dRhoDx);
            const su2double dudy = rhoInv*(dRhoUDy - u*dRhoDy);
            const su2double dudz = rhoInv*(dRhoUDz - u*dRhoDz);

            const su2double dvdx = rhoInv*(dRhoVDx - v*dRhoDx);
            const su2double dvdy = rhoInv*(dRhoVDy - v*dRhoDy);
            const su2double dvdz = rhoInv*(dRhoVDz - v*dRhoDz);

            const su2double dwdx = rhoInv*(dRhoWDx - w*dRhoDx);
            const su2double dwdy = rhoInv*(dRhoWDy - w*dRhoDy);
            const su2double dwdz = rhoInv*(dRhoWDz - w*dRhoDz);

            const su2double dStaticEnergyDx = rhoInv*(dRhoEDx - totalEnergy*dRhoDx)
                                            - u*dudx - v*dvdx - w*dwdx;
            const su2double dStaticEnergyDy = rhoInv*(dRhoEDy - totalEnergy*dRhoDy)
                                            - u*dudy - v*dvdy - w*dwdy;
            const su2double dStaticEnergyDz = rhoInv*(dRhoEDz - totalEnergy*dRhoDz)
                                            - u*dudz - v*dvdz - w*dwdz;

            const su2double divVel = dudx + dvdy + dwdz;

            /*--- Compute the pressure and the laminar viscosity. ---*/
            fluidModel->SetTDStateRhoe(sol[0], staticEnergy);
            const su2double pressure     = fluidModel->GetPressure();
            const su2double viscosityLam = fluidModel->GetLaminarViscosity();

            /*--- If an SGS model is used the eddy viscosity must be computed. ---*/
            su2double viscosityTurb = 0.0;
            if( sgsModelUsed ) {
              const su2double lenScale = volElem[lInd].lenScale/nPoly;
              viscosityTurb = sgsModel->ComputeEddyViscosity3D(sol[0], dudx, dudy, dudz,
                                                                dvdx, dvdy, dvdz, dwdx,
                                                                dwdy, dwdz, lenScale,
                                                                volElem[lInd].wallDistance[i]);
            }

            /* Compute the total viscosity and heat conductivity. Note that the heat
               conductivity is divided by the Cv, because gradients of internal energy
               are computed and not temperature. */
            const su2double viscosity = viscosityLam + viscosityTurb;
            const su2double kOverCv = viscosityLam *factHeatFluxLam
                                    + viscosityTurb*factHeatFluxTurb;

            /*--- Set the value of the second viscosity and compute the divergence
                  term in the viscous normal stresses. ---*/
            const su2double lambda     = -TWO3*viscosity;
            const su2double lamDivTerm =  lambda*divVel;

            /*--- Compute the viscous stress tensor and minus the heatflux vector. ---*/
            const su2double tauxx = 2.0*viscosity*dudx + lamDivTerm;
            const su2double tauyy = 2.0*viscosity*dvdy + lamDivTerm;
            const su2double tauzz = 2.0*viscosity*dwdz + lamDivTerm;

            const su2double tauxy = viscosity*(dudy + dvdx);
            const su2double tauxz = viscosity*(dudz + dwdx);
            const su2double tauyz = viscosity*(dvdz + dwdy);

            const su2double qx = kOverCv*dStaticEnergyDx;
            const su2double qy = kOverCv*dStaticEnergyDy;
            const su2double qz = kOverCv*dStaticEnergyDz;

            /* Compute the relative velocities w.r.t. the grid. */
            const su2double uRel = u - gridVel[0];
            const su2double vRel = v - gridVel[1];
            const su2double wRel = w - gridVel[2];

            /* Compute the viscous normal stress minus the pressure. */
            const su2double tauxxMP = tauxx - pressure;
            const su2double tauyyMP = tauyy - pressure;
            const su2double tauzzMP = tauzz - pressure;

            /* Set the pointer for the fluxes in this integration point. */
            su2double *flux = fluxes + nDim*iNPad + llNVar;

            /*--- Fluxes in r-direction. */
            const su2double ur = uRel*wDrdx + vRel*wDrdy + wRel*wDrdz;

            flux[0] = sol[0]*ur;
            flux[1] = sol[1]*ur - tauxxMP*wDrdx - tauxy*wDrdy - tauxz*wDrdz;
            flux[2] = sol[2]*ur - tauxy*wDrdx - tauyyMP*wDrdy - tauyz*wDrdz;
            flux[3] = sol[3]*ur - tauxz*wDrdx - tauyz*wDrdy - tauzzMP*wDrdz;
            flux[4] = sol[4]*ur - (u*tauxxMP + v*tauxy + w*tauxz + qx)*wDrdx
                                - (u*tauxy + v*tauyyMP + w*tauyz + qy)*wDrdy
                                - (u*tauxz + v*tauyz + w*tauzzMP + qz)*wDrdz;

            /*--- Fluxes in s-direction. */
            flux = flux + nPad;
            const su2double us = uRel*wDsdx + vRel*wDsdy + wRel*wDsdz;

            flux[0] = sol[0]*us;
            flux[1] = sol[1]*us - tauxxMP*wDsdx - tauxy*wDsdy - tauxz*wDsdz;
            flux[2] = sol[2]*us - tauxy*wDsdx - tauyyMP*wDsdy - tauyz*wDsdz;
            flux[3] = sol[3]*us - tauxz*wDsdx - tauyz*wDsdy - tauzzMP*wDsdz;
            flux[4] = sol[4]*us - (u*tauxxMP + v*tauxy + w*tauxz + qx)*wDsdx
                                - (u*tauxy + v*tauyyMP + w*tauyz + qy)*wDsdy
                                - (u*tauxz + v*tauyz + w*tauzzMP + qz)*wDsdz;

            /*--- Fluxes in t-direction. */
            flux = flux + nPad;
            const su2double ut = uRel*wDtdx + vRel*wDtdy + wRel*wDtdz;

            flux[0] = sol[0]*ut;
            flux[1] = sol[1]*ut - tauxxMP*wDtdx - tauxy*wDtdy - tauxz*wDtdz;
            flux[2] = sol[2]*ut - tauxy*wDtdx - tauyyMP*wDtdy - tauyz*wDtdz;
            flux[3] = sol[3]*ut - tauxz*wDtdx - tauyz*wDtdy - tauzzMP*wDtdz;
            flux[4] = sol[4]*ut - (u*tauxxMP + v*tauxy + w*tauxz + qx)*wDtdx
                                - (u*tauxy + v*tauyyMP + w*tauyz + qy)*wDtdy
                                - (u*tauxz + v*tauyz + w*tauzzMP + qz)*wDtdz;

            /*--- If needed, compute the body forces in this integration point.
                  Note that the source terms are multiplied with minus the
                  integration weight in order to be consistent with the
                  formulation of the residual. Note that for the energy source
                  term the absolute velocity must be taken and not the
                  relative. ---*/
            if( bodyForce ) {
              su2double *source         = sources + iNPad + llNVar;
              const su2double weightJac = weights[i]*jac;

              source[0] =  0.0;
              source[1] = -weightJac*bodyForceVector[0];
              source[2] = -weightJac*bodyForceVector[1];
              source[3] = -weightJac*bodyForceVector[2];
              source[4] = -weightJac*(u*bodyForceVector[0] + v*bodyForceVector[1]
                        +             w*bodyForceVector[2]);
            }
          }
        }

        break;
      }
    }

    /* Initialize addSourceTerms to bodyForce. The value of addSourceTerms
       is set to true when a manufactured solution is computed. */
    bool addSourceTerms = bodyForce;

    /* Check whether or not a manufactured solution is used. */
    if( verificationSolution ) {
      if( verificationSolution->IsManufacturedSolution() ) {

        /*--- For the manufactured solutions a source term must be added. If a
              standard source term has not been specified, initialize the source
              terms to zero and set addSourceTerms to true. ---*/
        addSourceTerms = true;
        if( !bodyForce ) {
          for(unsigned short i=0; i<(nInt*nPad); ++i)
            sources[i] = 0.0;
        }

        /*--- Loop over the chunk of elements and its integration points. ---*/
        for(unsigned short ll=0; ll<llEnd; ++ll) {
          const unsigned short llNVar = ll*nVar;
          const unsigned long  lInd   = l + ll;
          for(unsigned short i=0; i<nInt; ++i) {
            const unsigned short iNPad = i*nPad;

            /* Determine the integration weight multiplied by the Jacobian. */
            const su2double *metricTerms = volElem[lInd].metricTerms.data()
                                         + i*nMetricPerPoint;
            const su2double weightJac    = weights[i]*metricTerms[0];

            /* Set the pointer to the coordinates in this integration point and
               call the function to compute the source terms for the manufactured
               solution. */
            const su2double *coor = volElem[lInd].coorIntegrationPoints.data() + i*nDim;

            su2double sourceMan[5];

            verificationSolution->GetMMSSourceTerm(coor, time, sourceMan);

            /*--- Subtract the source term of the manufactured solution, multiplied
                  by the appropriate weight, from the possibly earlier computed
                  source term. It is subtracted in order to be consistent with
                  the definition of the residual used in this code. ---*/
            su2double *source = sources + iNPad + llNVar;
            for(unsigned short k=0; k<nVar; ++k)
              source[k] -= weightJac*sourceMan[k];
          }
        }
      }
    }

    /*------------------------------------------------------------------------*/
    /*--- Step 3: Compute the contribution to the residuals from the       ---*/
    /*---         integration over the volume element.                     ---*/
    /*------------------------------------------------------------------------*/

    /* Call the general function to carry out the matrix product.
       Use solDOFs as a temporary storage for the matrix product. */
    blasFunctions->Gemm(nDOFs, nPad, nInt*nDim, matDerBasisIntTrans, fluxes, solDOFs, config);

    /* Add the contribution from the source terms, if needed. Use solAndGradInt
       as temporary storage for the matrix product. */
    if( addSourceTerms ) {

      /* Call the general function to carry out the matrix product. */
      blasFunctions->Gemm(nDOFs, nPad, nInt, matBasisIntTrans, sources, solAndGradInt, config);

      /* Add the residuals due to source terms to the volume residuals */
      for(unsigned short i=0; i<(nDOFs*nPad); ++i)
        solDOFs[i] += solAndGradInt[i];
    }

    /* Loop over the elements in this chunk to store the residuals
       in the appropriate locations. */
    for(unsigned short ll=0; ll<llEnd; ++ll) {
      const unsigned short llNVar = ll*nVar;
      const unsigned long  lInd   = l + ll;

      /* Easier storage of the residuals for this volume element. */
      su2double *res = vecResDOFs.data() + nVar*volElem[lInd].offsetDOFsSolLocal;

      /* Loop over the DOFs and copy the data. */
      for(unsigned short i=0; i<nDOFs; ++i)
        for(unsigned short mm=0; mm<nVar; ++mm)
           res[i*nVar+mm] = solDOFs[i*nPad+llNVar+mm];
    }

    /* Update the value of the counter l to the end index of the
       current chunk. */
    l = lEnd;
  }
}

void CFEMDGNSSolver::ResidualFaces(CConfig             *config,
                                     const unsigned long indFaceBeg,
                                     const unsigned long indFaceEnd,
                                     unsigned long       &indResFaces,
                                     CNumerics           *numerics,
                                     su2double           *workArray) {
  SU2_ZONE_SCOPED

  /* Determine the number of faces that are treated simultaneously
     in the matrix products to obtain good gemm performance. */
  const unsigned short nPadInput  = config->GetSizeMatMulPadding();
  const unsigned short nFaceSimul = nPadInput/nVar;

  /* Determine the minimum padded size in the matrix multiplications, which
     corresponds to 64 byte alignment. */
  const unsigned short nPadMin = 64/sizeof(passivedouble);

  /*--- Loop over the requested range of matching faces. Multiple faces
        are treated simultaneously to improve the performance of the matrix
        multiplications. As a consequence, the update of the counter l
        happens at the end of this loop section. ---*/
  for(unsigned long l=indFaceBeg; l<indFaceEnd;) {

    /* Determine the end index for this chunk of faces and the padded
       N value in the gemm computations. */
    unsigned long lEnd;
    unsigned short ind, llEnd, nPad;

    MetaDataChunkOfElem(matchingInternalFaces, l, indFaceEnd, nFaceSimul,
                        nPadMin, lEnd, ind, llEnd, nPad);

    /* Get the necessary data from the standard face. */
    const unsigned short nInt = standardMatchingFacesSol[ind].GetNIntegration();
    const su2double *weights  = standardMatchingFacesSol[ind].GetWeightsIntegration();

    const unsigned short nDOFsFace0 = standardMatchingFacesSol[ind].GetNDOFsFaceSide0();
    const unsigned short nDOFsFace1 = standardMatchingFacesSol[ind].GetNDOFsFaceSide1();

    const unsigned short nDOFsElem0  = standardMatchingFacesSol[ind].GetNDOFsElemSide0();
    const unsigned short nDOFsElem1  = standardMatchingFacesSol[ind].GetNDOFsElemSide1();

    /*--- Set the pointers for the local arrays. ---*/
    unsigned int sizeFluxes = nInt*nDim;
    sizeFluxes = nPad*max(sizeFluxes, (unsigned int) max(nDOFsElem0, nDOFsElem1));

    const unsigned int sizeGradSolInt = nInt*nDim*nPad;

    su2double *solIntL       = workArray;
    su2double *solIntR       = solIntL       + nPad*max(nInt, nDOFsElem0);
    su2double *viscosityIntL = solIntR       + nPad*max(nInt, nDOFsElem1);
    su2double *kOverCvIntL   = viscosityIntL + llEnd*nInt;
    su2double *viscosityIntR = kOverCvIntL   + llEnd*nInt;
    su2double *kOverCvIntR   = viscosityIntR + llEnd*nInt;
    su2double *gradSolInt    = kOverCvIntR   + llEnd*nInt;
    su2double *fluxes        = gradSolInt    + sizeGradSolInt;
    su2double *viscFluxes    = fluxes        + sizeFluxes;

    /*------------------------------------------------------------------------*/
    /*--- Step 1: Compute the inviscid fluxes in the integration points of ---*/
    /*---         this chunk of matching faces.                            ---*/
    /*------------------------------------------------------------------------*/

    InviscidFluxesInternalMatchingFace(config, l, lEnd, nPad,
                                       solIntL, solIntR, fluxes, numerics);

    /*------------------------------------------------------------------------*/
    /*--- Step 2: Compute the viscous fluxes in the integration points of  ---*/
    /*---         this chunk of matching faces and subtract them from the  ---*/
    /*---         already computed inviscid fluxes.                        ---*/
    /*------------------------------------------------------------------------*/

    /*---------------------------*/
    /*--- Side 0 of the face. ---*/
    /*---------------------------*/

    /* Get the matrix, which contains the derivatives w.r.t. the
       parametric coordinates of the basis functions. */
    const su2double *derBasisElem = standardMatchingFacesSol[ind].GetMatDerBasisElemIntegrationSide0();

    /* Set the pointer solElem to viscFluxes. This is just for readability,
       as the same memory can be used for the storage of the solution of the
       DOFs of the element and the viscous fluxes to be computed. */
    su2double *solElem = viscFluxes;

    /*--- Loop over the faces in this chunk to set the conserved variables
          in the DOFs of the faces. */
    for(unsigned long ll=l; ll<lEnd; ++ll) {
      const unsigned short llRel  = ll - l;
      const unsigned short llNVar = llRel*nVar;

      /* Determine the time level of the face, which is the minimum
         of the levels of the adjacent elements. */
      const unsigned long elemID0 = matchingInternalFaces[ll].elemID0;
      const unsigned long elemID1 = matchingInternalFaces[ll].elemID1;
      const unsigned short timeLevelFace = min(volElem[elemID0].timeLevel,
                                               volElem[elemID1].timeLevel);

      /* Determine the offset that must be applied to access the correct data
         for this elemID0 in the working vector of the solution. If the element
         has the same time level as the face offsetDOFsSolThisTimeLevel is used,
         otherwise offsetDOFsSolPrevTimeLevel is the correct value. */
      unsigned long offset;
      if(volElem[elemID0].timeLevel == timeLevelFace) {
        offset = volElem[elemID0].offsetDOFsSolLocal
               - volElem[elemID0].offsetDOFsSolThisTimeLevel;
      }
      else {
        offset = volElem[elemID0].offsetDOFsSolLocal
               - volElem[elemID0].offsetDOFsSolPrevTimeLevel;
      }

      /*--- Store the solution of the DOFs of the elemID0 in the correct
            sequence, such that a generalized approach is possible. ---*/
      const unsigned long *doFsElem = matchingInternalFaces[ll].doFsSolElementSide0.data();
      for(unsigned short i=0; i<nDOFsElem0; ++i) {
        const su2double *solDOF = vecWorkSolDOFs[timeLevelFace].data()
                                + nVar*(doFsElem[i] - offset);
        su2double       *sol    = solElem + nPad*i + llNVar;
        for(unsigned short mm=0; mm<nVar; ++mm)
          sol[mm] = solDOF[mm];
      }
    }

    /* Compute the gradients w.r.t. the parametric coordinates in the integration
       points. Call the general function to carry out the matrix product. */
    blasFunctions->Gemm(nInt*nDim, nPad, nDOFsElem0, derBasisElem, solElem, gradSolInt, config);

    /*--- Loop over the faces in this chunk to compute the viscous flux
          vector for side 0. */
    for(unsigned long ll=l; ll<lEnd; ++ll) {

      /* Determine the ID of the adjacent element. */
      const unsigned short llRel = ll - l;
      const unsigned long elemID0 = matchingInternalFaces[ll].elemID0;

      /* Call the general function to compute the viscous flux in normal
         direction for side 0. */
      ViscousNormalFluxFace(&volElem[elemID0], llRel, nInt, nPad,
                            0.0, false, solIntL, gradSolInt,
                            matchingInternalFaces[ll].metricCoorDerivFace0.data(),
                            matchingInternalFaces[ll].metricNormalsFace.data(),
                            matchingInternalFaces[ll].wallDistance.data(),
                            viscFluxes, viscosityIntL, kOverCvIntL);
    }

    /*--- Subtract half of the viscous fluxes from the inviscid fluxes. The
          factor 0.5 comes from the fact that the average of the viscous fluxes
          of side 0 and side 1 must be taken in the DG-FEM formulation. ---*/
    for(unsigned short j=0; j<(nPad*nInt); ++j) fluxes[j] -= 0.5*viscFluxes[j];

    /*---------------------------*/
    /*--- Side 1 of the face. ---*/
    /*---------------------------*/

    /* Get the matrix, which contains the derivatives w.r.t. the
       parametric coordinates of the basis functions. */
    derBasisElem = standardMatchingFacesSol[ind].GetMatDerBasisElemIntegrationSide1();

    /*--- Loop over the faces in this chunk to set the conserved variables
          in the DOFs of the faces. */
    for(unsigned long ll=l; ll<lEnd; ++ll) {
      const unsigned short llRel  = ll - l;
      const unsigned short llNVar = llRel*nVar;

      /* Determine the time level of the face, which is the minimum
         of the levels of the adjacent elements. */
      const unsigned long elemID0 = matchingInternalFaces[ll].elemID0;
      const unsigned long elemID1 = matchingInternalFaces[ll].elemID1;
      const unsigned short timeLevelFace = min(volElem[elemID0].timeLevel,
                                               volElem[elemID1].timeLevel);

      /* Determine the offset that must be applied to access the correct data
         for this elemID0 in the working vector of the solution. If the element
         has the same time level as the face offsetDOFsSolThisTimeLevel is used,
         otherwise offsetDOFsSolPrevTimeLevel is the correct value. */
      unsigned long offset;
      if(volElem[elemID1].timeLevel == timeLevelFace) {
        offset = volElem[elemID1].offsetDOFsSolLocal
               - volElem[elemID1].offsetDOFsSolThisTimeLevel;
      }
      else {
        offset = volElem[elemID1].offsetDOFsSolLocal
               - volElem[elemID1].offsetDOFsSolPrevTimeLevel;
      }

      /*--- Store the solution of the DOFs of the elemID1 in the correct
            sequence, such that a generalized approach is possible. ---*/
      const unsigned long *doFsElem = matchingInternalFaces[ll].doFsSolElementSide1.data();
      for(unsigned short i=0; i<nDOFsElem1; ++i) {
        const su2double *solDOF = vecWorkSolDOFs[timeLevelFace].data()
                                + nVar*(doFsElem[i] - offset);
        su2double       *sol    = solElem + nPad*i + llNVar;
        for(unsigned short mm=0; mm<nVar; ++mm)
          sol[mm] = solDOF[mm];
      }
    }

    /* Compute the gradients w.r.t. the parametric coordinates in the integration
       points. Call the general function to carry out the matrix product. */
    blasFunctions->Gemm(nInt*nDim, nPad, nDOFsElem1, derBasisElem, solElem, gradSolInt, config);

    /*--- Loop over the faces in this chunk to compute the viscous flux
          vector for side 1. */
    for(unsigned long ll=l; ll<lEnd; ++ll) {

      /* Determine the ID of the adjacent element. */
      const unsigned short llRel = ll - l;
      const unsigned long elemID1 = matchingInternalFaces[ll].elemID1;

      /* Call the general function to compute the viscous flux in normal
         direction for side 1. */
      ViscousNormalFluxFace(&volElem[elemID1], llRel, nInt, nPad,
                            0.0, false, solIntR, gradSolInt,
                            matchingInternalFaces[ll].metricCoorDerivFace1.data(),
                            matchingInternalFaces[ll].metricNormalsFace.data(),
                            matchingInternalFaces[ll].wallDistance.data(),
                            viscFluxes, viscosityIntR, kOverCvIntR);
    }

    /*--- Subtract half of the viscous fluxes from the inviscid fluxes. ---*/
    for(unsigned short j=0; j<(nPad*nInt); ++j) fluxes[j] -= 0.5*viscFluxes[j];

    /*------------------------------------------------------------------------*/
    /*--- Step 3: Compute the penalty terms in the integration points of   ---*/
    /*---         this chunk of matching faces and add them to the already ---*/
    /*---         stored inviscid and viscous fluxes.                      ---*/
    /*------------------------------------------------------------------------*/

    /* Get the required constant needed for the penalty terms. */
    const su2double constPenFace = standardMatchingFacesSol[ind].GetPenaltyConstant();

    /*--- Loop over the faces in this chunk to compute the penalty fluxes. ---*/
    for(unsigned long ll=l; ll<lEnd; ++ll) {

      /* Get the length scales of the adjacent elements. */
      const unsigned short llRel = ll - l;
      const unsigned long elemID0 = matchingInternalFaces[ll].elemID0;
      const unsigned long elemID1 = matchingInternalFaces[ll].elemID1;

      const su2double lenScale0 = volElem[elemID0].lenScale;
      const su2double lenScale1 = volElem[elemID1].lenScale;

      /* Call the function PenaltyTermsFluxFace to compute the actual penalty
         terms. Use the array viscFluxes as storage. */
      PenaltyTermsFluxFace(llRel, nInt, nPad, solIntL, solIntR, viscosityIntL,
                           viscosityIntR, kOverCvIntL, kOverCvIntR,
                           constPenFace, lenScale0, lenScale1,
                           matchingInternalFaces[ll].metricNormalsFace.data(),
                           viscFluxes);
    }

    /* Add the penalty fluxes to the earlier computed fluxes. */
    for(unsigned short j=0; j<(nPad*nInt); ++j) fluxes[j] += viscFluxes[j];

    /* Multiply the fluxes with the integration weight of the corresponding
       integration point. */
    for(unsigned short i=0; i<nInt; ++i) {
      su2double *flux = fluxes + i*nPad;

      for(unsigned short j=0; j<nPad; ++j)
        flux[j] *= weights[i];
    }

    /*------------------------------------------------------------------------*/
    /*--- Step 4: Compute the contribution to the residuals from the       ---*/
    /*---         integration over this internal matching face.            ---*/
    /*------------------------------------------------------------------------*/

    /* Set the value of the offset of the residual between each of the fused
       faces. This depends whether or not symmetrizing terms are stored.
       Also set the location where the symmetrizing terms of the first face
       must be stored. */
    unsigned long offsetRes = nDOFsFace0 + nDOFsFace1;
    if( symmetrizingTermsPresent ) offsetRes += nDOFsElem0 + nDOFsElem1;

    unsigned long indResSym = indResFaces + nDOFsFace0 + nDOFsFace1;

    /* Get the correct form of the basis functions needed for the matrix
       multiplication to compute the residual. Use gradSolInt as a temporary
       buffer to store this product. */
    const su2double *basisFaceTrans = standardMatchingFacesSol[ind].GetBasisFaceIntegrationTransposeSide0();
    su2double *resSide0 = gradSolInt;

    /* Call the general function to carry out the matrix product. */
    blasFunctions->Gemm(nDOFsFace0, nPad, nInt, basisFaceTrans, fluxes, resSide0, config);

    /* Check if the number of DOFs on both sides of the face is different.
       In that case also the matrix product with the basis functions on side 1
       must be carried out. Use viscFluxes as a temporary buffer to store
       this product. */
    su2double *resSide1 = viscFluxes;
    if(nDOFsFace1 != nDOFsFace0) {
      basisFaceTrans = standardMatchingFacesSol[ind].GetBasisFaceIntegrationTransposeSide1();
      blasFunctions->Gemm(nDOFsFace1, nPad, nInt, basisFaceTrans, fluxes, resSide1, config);
    }

    /* Loop over the number of faces in this chunk. */
    for(unsigned short ll=0; ll<llEnd; ++ll) {
      const unsigned short llNVar = ll*nVar;

      /* Set the pointer in the residual array where the residual of side 0
         and side 1 of this face must be stored. Update the counter. */
      su2double *resFace0 = vecResFaces.data() + indResFaces*nVar;
      su2double *resFace1 = vecResFaces.data() + (indResFaces+nDOFsFace0)*nVar;
      indResFaces        += offsetRes;

      /* Loop over the DOFs and copy the data for side 0. */
      for(unsigned short i=0; i<nDOFsFace0; ++i)
        for(unsigned short mm=0; mm<nVar; ++mm)
          resFace0[nVar*i+mm] = resSide0[nPad*i+llNVar+mm];

      /* If the number of DOFs on both sides is the same, then the residual
         of side 1 is obtained by simply negating the residual of side 0.
         Otherwise a copy must be carried out and the residual negated,
         because the normal is pointing into the adjacent element for side 1. */
      if(nDOFsFace1 == nDOFsFace0) {
        for(unsigned short i=0; i<(nVar*nDOFsFace1); ++i)
          resFace1[i] = -resFace0[i];
      }
      else {
        for(unsigned short i=0; i<nDOFsFace1; ++i)
          for(unsigned short mm=0; mm<nVar; ++mm)
            resFace1[nVar*i+mm] = -resSide1[nPad*i+llNVar+mm];
      }
    }

    /*------------------------------------------------------------------------*/
    /*--- Step 5: Compute and distribute the symmetrizing terms, if        ---*/
    /*---         present. Note that these terms must be distributed to    ---*/
    /*---         DOFs of the adjacent element, not only of the face.      ---*/
    /*------------------------------------------------------------------------*/

    if( symmetrizingTermsPresent ) {

      /* Use gradSolInt as a buffer to store the parametric fluxes. */
      su2double *paramFluxes = gradSolInt;

      /* The symmetrizing fluxes will be multiplied by 0.5 times the theta
         parameter. Store this factor a bit easier. */
      const su2double halfTheta = 0.5*config->GetThetaInteriorPenaltyDGFEM();

      /* Loop over the faces in this chunk to compute the symmetrizing fluxes. */
      for(unsigned long ll=l; ll<lEnd; ++ll) {

        /* Compute the symmetrizing fluxes in the nDim directions in the
           integration points of the face. */
        const unsigned short llRel = ll - l;
        SymmetrizingFluxesFace(llRel, nInt, nPad, solIntL, solIntR, viscosityIntL,
                               viscosityIntR, kOverCvIntL, kOverCvIntR,
                               matchingInternalFaces[ll].metricNormalsFace.data(),
                               fluxes);

        /* Transform the fluxes, such that they must be multiplied with the
           gradients w.r.t. the parametric coordinates rather than the
           Cartesian coordinates of the basis functions. Also a multiplication
           with the integration weight and the theta parameter is carried out.
           In this loop only side 0 of the face is treated. */
        TransformSymmetrizingFluxes(llRel, nInt, nPad, halfTheta, fluxes, weights,
                                    matchingInternalFaces[ll].metricCoorDerivFace0.data(),
                                    paramFluxes);
      }

      /* Call the general function to carry out the matrix product to compute
         the residual for side 0. Use solIntL as storage for the residual. */
      const su2double *derBasisElemTrans = standardMatchingFacesSol[ind].GetMatDerBasisElemIntegrationTransposeSide0();
      blasFunctions->Gemm(nDOFsElem0, nPad, nInt*nDim, derBasisElemTrans, paramFluxes, solIntL, config);

      /* Loop over the faces in this chunk to compute the transformed
         symmetrizing fluxes for side 1. */
      for(unsigned long ll=l; ll<lEnd; ++ll) {
        const unsigned short llRel = ll - l;
        TransformSymmetrizingFluxes(llRel, nInt, nPad, halfTheta, fluxes, weights,
                                    matchingInternalFaces[ll].metricCoorDerivFace1.data(),
                                    paramFluxes);
      }

      /* Call the general function to carry out the matrix product to compute
         the residual for side 1. Note that the symmetrizing residual should not
         be negated, because two minus signs enter the formulation for side 1,
         which cancel each other. Use solIntR as storage for the residual. */
      derBasisElemTrans = standardMatchingFacesSol[ind].GetMatDerBasisElemIntegrationTransposeSide1();
      blasFunctions->Gemm(nDOFsElem1, nPad, nInt*nDim, derBasisElemTrans, paramFluxes, solIntR, config);

      /* Loop over the number of faces in this chunk. */
      for(unsigned short ll=0; ll<llEnd; ++ll) {
        const unsigned short llNVar = ll*nVar;

        /* Set the pointer in the residual array where the residual of side 0
           and side 1 of this face must be stored. Update the counter. */
        su2double *resElem0 = vecResFaces.data() + indResSym*nVar;
        su2double *resElem1 = vecResFaces.data() + (indResSym+nDOFsElem0)*nVar;
        indResSym          += offsetRes;

        /* Loop over the DOFs of the element and copy the data for side 0. */
        for(unsigned short i=0; i<nDOFsElem0; ++i)
          for(unsigned short mm=0; mm<nVar; ++mm)
            resElem0[nVar*i+mm] = solIntL[nPad*i+llNVar+mm];

        /* Loop over the DOFs of the element and copy the data for side 1. */
        for(unsigned short i=0; i<nDOFsElem1; ++i)
          for(unsigned short mm=0; mm<nVar; ++mm)
            resElem1[nVar*i+mm] = solIntR[nPad*i+llNVar+mm];
      }
    }

    /* Update the value of the counter l to the end index of the
       current chunk. */
    l = lEnd;
  }
}

void CFEMDGNSSolver::ViscousNormalFluxFace(const CVolumeElementFEM *adjVolElem,
                                             const unsigned short    indFaceChunk,
                                             const unsigned short    nInt,
                                             const unsigned short    nPad,
                                             const su2double         wallHeatFlux,
                                             const bool              heatFluxPrescribed,
                                             const su2double         *solInt,
                                             const su2double         *gradSolInt,
                                             const su2double         *metricCoorDerivFace,
                                             const su2double         *metricNormalsFace,
                                             const su2double         *wallDistanceInt,
                                                   su2double         *viscNormFluxes,
                                                   su2double         *viscosityInt,
                                                   su2double         *kOverCvInt) {
  SU2_ZONE_SCOPED

  /* Multiplication factor for the heat flux. It is set to zero if the wall heat flux
     is prescribed, such that the computed heat flux is zero, and to one otherwise. */
  const su2double factHeatFlux = heatFluxPrescribed ? su2double(0.0): su2double(1.0);

  /* Set the value of the prescribed heat flux for the same reason. */
  const su2double heatFlux = heatFluxPrescribed ? wallHeatFlux : su2double(0.0);

  /* Compute the length scale for the LES of the adjacent element. */
  const unsigned short iind  = adjVolElem->indStandardElement;
  unsigned short       nPoly = standardElementsSol[iind].GetNPoly();
  if(nPoly == 0) nPoly = 1;

  const su2double lenScaleLES = adjVolElem->lenScale/nPoly;

  /* Determine the offset between r- and -s-derivatives, which is also the
     offset between s- and t-derivatives. */
  const unsigned short offDeriv = nPad*nInt;

  /* Make a distinction between two and three space dimensions
     in order to have the most efficient code. */
  switch( nDim ) {

    case 2: {

      /* 2D simulation. Loop over the integration points to
         compute the viscous fluxes. */
      for(unsigned short i=0; i<nInt; ++i) {

        /* Easier storage of the metric terms needed to compute the Cartesian
           gradients in this integration point and the starting locations of
           the solution and the gradients, w.r.t. the parametric coordinates
           of this solution. */
        const unsigned short offPointer = nPad*i + nVar*indFaceChunk;
        const su2double *metricTerms = metricCoorDerivFace + i*nDim*nDim;
        const su2double *sol         = solInt     + offPointer;
        const su2double *dSolDr      = gradSolInt + offPointer;
        const su2double *dSolDs      = dSolDr     + offDeriv;

        /* Easier storage of the metric terms in this integration point. */
        const su2double drdx = metricTerms[0];
        const su2double drdy = metricTerms[1];

        const su2double dsdx = metricTerms[2];
        const su2double dsdy = metricTerms[3];

        /*--- Compute the Cartesian gradients of the solution. ---*/
        su2double solGradCart[4][2];

        solGradCart[0][0] = dSolDr[0]*drdx + dSolDs[0]*dsdx;
        solGradCart[1][0] = dSolDr[1]*drdx + dSolDs[1]*dsdx;
        solGradCart[2][0] = dSolDr[2]*drdx + dSolDs[2]*dsdx;
        solGradCart[3][0] = dSolDr[3]*drdx + dSolDs[3]*dsdx;

        solGradCart[0][1] = dSolDr[0]*drdy + dSolDs[0]*dsdy;
        solGradCart[1][1] = dSolDr[1]*drdy + dSolDs[1]*dsdy;
        solGradCart[2][1] = dSolDr[2]*drdy + dSolDs[2]*dsdy;
        solGradCart[3][1] = dSolDr[3]*drdy + dSolDs[3]*dsdy;

        /*--- Call the function ViscousNormalFluxIntegrationPoint to compute the
              actual normal viscous flux. The viscosity and thermal conductivity
              are stored for later use. ---*/
        const su2double *normal  = metricNormalsFace + i*(nDim+1);
        su2double *normalFlux    = viscNormFluxes + offPointer;
        const su2double wallDist = wallDistanceInt ? wallDistanceInt[i] : 0.0;

        su2double viscosity, kOverCv;

        ViscousNormalFluxIntegrationPoint2D(sol, solGradCart, normal, heatFlux,
                                             factHeatFlux, wallDist, lenScaleLES,
                                             viscosity, kOverCv, normalFlux);

        const unsigned short ind = indFaceChunk*nInt + i;
        viscosityInt[ind] = viscosity;
        kOverCvInt[ind]   = kOverCv;
      }

      break;
    }

    /*------------------------------------------------------------------------*/

    case 3: {

      /* 3D simulation. Loop over the integration points to
         compute the viscous fluxes. */
      for(unsigned short i=0; i<nInt; ++i) {

        /* Easier storage of the metric terms needed to compute the Cartesian
           gradients in this integration point and the starting locations of
           the solution and the gradients, w.r.t. the parametric coordinates
           of this solution. */
        const unsigned short offPointer = nPad*i + nVar*indFaceChunk;
        const su2double *metricTerms = metricCoorDerivFace + i*nDim*nDim;
        const su2double *sol         = solInt     + offPointer;
        const su2double *dSolDr      = gradSolInt + offPointer;
        const su2double *dSolDs      = dSolDr     + offDeriv;
        const su2double *dSolDt      = dSolDs     + offDeriv;

        /* Easier storage of the metric terms in this integration point. */
        const su2double drdx = metricTerms[0];
        const su2double drdy = metricTerms[1];
        const su2double drdz = metricTerms[2];

        const su2double dsdx = metricTerms[3];
        const su2double dsdy = metricTerms[4];
        const su2double dsdz = metricTerms[5];

        const su2double dtdx = metricTerms[6];
        const su2double dtdy = metricTerms[7];
        const su2double dtdz = metricTerms[8];

        /*--- Compute the Cartesian gradients of the solution. ---*/
        su2double solGradCart[5][3];

        solGradCart[0][0] = dSolDr[0]*drdx + dSolDs[0]*dsdx + dSolDt[0]*dtdx;
        solGradCart[1][0] = dSolDr[1]*drdx + dSolDs[1]*dsdx + dSolDt[1]*dtdx;
        solGradCart[2][0] = dSolDr[2]*drdx + dSolDs[2]*dsdx + dSolDt[2]*dtdx;
        solGradCart[3][0] = dSolDr[3]*drdx + dSolDs[3]*dsdx + dSolDt[3]*dtdx;
        solGradCart[4][0] = dSolDr[4]*drdx + dSolDs[4]*dsdx + dSolDt[4]*dtdx;

        solGradCart[0][1] = dSolDr[0]*drdy + dSolDs[0]*dsdy + dSolDt[0]*dtdy;
        solGradCart[1][1] = dSolDr[1]*drdy + dSolDs[1]*dsdy + dSolDt[1]*dtdy;
        solGradCart[2][1] = dSolDr[2]*drdy + dSolDs[2]*dsdy + dSolDt[2]*dtdy;
        solGradCart[3][1] = dSolDr[3]*drdy + dSolDs[3]*dsdy + dSolDt[3]*dtdy;
        solGradCart[4][1] = dSolDr[4]*drdy + dSolDs[4]*dsdy + dSolDt[4]*dtdy;

        solGradCart[0][2] = dSolDr[0]*drdz + dSolDs[0]*dsdz + dSolDt[0]*dtdz;
        solGradCart[1][2] = dSolDr[1]*drdz + dSolDs[1]*dsdz + dSolDt[1]*dtdz;
        solGradCart[2][2] = dSolDr[2]*drdz + dSolDs[2]*dsdz + dSolDt[2]*dtdz;
        solGradCart[3][2] = dSolDr[3]*drdz + dSolDs[3]*dsdz + dSolDt[3]*dtdz;
        solGradCart[4][2] = dSolDr[4]*drdz + dSolDs[4]*dsdz + dSolDt[4]*dtdz;

        /*--- Call the function ViscousNormalFluxIntegrationPoint to compute the
              actual normal viscous flux. The viscosity and thermal conductivity
              are stored for later use. ---*/
        const su2double *normal  = metricNormalsFace + i*(nDim+1);
        su2double *normalFlux    = viscNormFluxes + offPointer;
        const su2double wallDist = wallDistanceInt ? wallDistanceInt[i] : 0.0;

        su2double viscosity, kOverCv;

        ViscousNormalFluxIntegrationPoint3D(sol, solGradCart, normal, heatFlux,
                                             factHeatFlux, wallDist, lenScaleLES,
                                             viscosity, kOverCv, normalFlux);

        const unsigned short ind = indFaceChunk*nInt + i;
        viscosityInt[ind] = viscosity;
        kOverCvInt[ind]   = kOverCv;
      }

      break;
    }
  }
}

void CFEMDGNSSolver::ViscousNormalFluxIntegrationPoint2D(const su2double *sol,
                                                            const su2double solGradCart[4][2],
                                                            const su2double *normal,
                                                            const su2double heatFlux,
                                                            const su2double factHeatFlux,
                                                            const su2double wallDist,
                                                            const su2double lenScaleLES,
                                                                  su2double &viscosity,
                                                                  su2double &kOverCv,
                                                                  su2double *normalFlux) {
  SU2_ZONE_SCOPED

  /* Constant factor present in the heat flux vector, namely the ratio of
     thermal conductivity and viscosity. */
  const su2double factHeatFluxLam  = gamma/prandtlLam;
  const su2double factHeatFluxTurb = gamma/prandtlTurb;

  /*--- Compute the velocities and static energy in this integration point. ---*/
  const su2double rhoInv = 1.0/sol[0];
  const su2double u = rhoInv*sol[1];
  const su2double v = rhoInv*sol[2];

  const su2double totalEnergy  = rhoInv*sol[3];
  const su2double staticEnergy = totalEnergy - 0.5*(u*u + v*v);

  /*--- Compute the Cartesian gradients of the velocities and static energy
        in this integration point and also the divergence of the velocity. ---*/
  const su2double dudx = rhoInv*(solGradCart[1][0] - u*solGradCart[0][0]);
  const su2double dudy = rhoInv*(solGradCart[1][1] - u*solGradCart[0][1]);

  const su2double dvdx = rhoInv*(solGradCart[2][0] - v*solGradCart[0][0]);
  const su2double dvdy = rhoInv*(solGradCart[2][1] - v*solGradCart[0][1]);

  const su2double dStaticEnergyDx = rhoInv*(solGradCart[3][0]
                                  -         totalEnergy*solGradCart[0][0])
                                  - u*dudx - v*dvdx;
  const su2double dStaticEnergyDy = rhoInv*(solGradCart[3][1]
                                  -         totalEnergy*solGradCart[0][1])
                                  - u*dudy - v*dvdy;

  const su2double divVel = dudx + dvdy;

  /*--- Compute the laminar viscosity. ---*/
  fluidModel->SetTDStateRhoe(sol[0], staticEnergy);
  const su2double viscosityLam = fluidModel->GetLaminarViscosity();

  /*--- Compute the eddy viscosity, if needed. ---*/
  su2double viscosityTurb = 0.0;
  if( sgsModelUsed )
    viscosityTurb = sgsModel->ComputeEddyViscosity2D(sol[0], dudx, dudy, dvdx,
                                                      dvdy, lenScaleLES, wallDist);

  /* Compute the total viscosity and heat conductivity. Note that the heat
     conductivity is divided by the Cv, because gradients of internal energy
     are computed and not temperature. */
  viscosity = viscosityLam + viscosityTurb;
  kOverCv   = viscosityLam*factHeatFluxLam + viscosityTurb*factHeatFluxTurb;

  /*--- Set the value of the second viscosity and compute the divergence
        term in the viscous normal stresses. ---*/
  const su2double lambda     = -TWO3*viscosity;
  const su2double lamDivTerm =  lambda*divVel;

  /*--- Compute the viscous stress tensor and minus the heatflux vector.
        The heat flux vector is multiplied by factHeatFlux, such that the
        case of a prescribed heat flux is treated correctly. ---*/
  const su2double tauxx = 2.0*viscosity*dudx + lamDivTerm;
  const su2double tauyy = 2.0*viscosity*dvdy + lamDivTerm;
  const su2double tauxy = viscosity*(dudy + dvdx);

  const su2double qx = factHeatFlux*kOverCv*dStaticEnergyDx;
  const su2double qy = factHeatFlux*kOverCv*dStaticEnergyDy;

  /* Compute the unscaled normal vector. */
  const su2double nx = normal[0]*normal[2];
  const su2double ny = normal[1]*normal[2];

  /*--- Compute the viscous normal flux. Note that the energy flux get a
        contribution from both the prescribed and the computed heat flux.
        At least one of these terms is zero. ---*/
  normalFlux[0] = 0.0;
  normalFlux[1] = tauxx*nx + tauxy*ny;
  normalFlux[2] = tauxy*nx + tauyy*ny;
  normalFlux[3] = normal[2]*heatFlux
                + (u*tauxx + v*tauxy + qx)*nx + (u*tauxy + v*tauyy + qy)*ny;
}

void CFEMDGNSSolver::ViscousNormalFluxIntegrationPoint3D(const su2double *sol,
                                                            const su2double solGradCart[5][3],
                                                            const su2double *normal,
                                                            const su2double heatFlux,
                                                            const su2double factHeatFlux,
                                                            const su2double wallDist,
                                                            const su2double lenScaleLES,
                                                                  su2double &viscosity,
                                                                  su2double &kOverCv,
                                                                  su2double *normalFlux) {
  SU2_ZONE_SCOPED

  /* Constant factor present in the heat flux vector, namely the ratio of
     thermal conductivity and viscosity. */
  const su2double factHeatFluxLam  = gamma/prandtlLam;
  const su2double factHeatFluxTurb = gamma/prandtlTurb;

  /*--- Compute the velocities and static energy in this integration point. ---*/
  const su2double rhoInv = 1.0/sol[0];
  const su2double u = rhoInv*sol[1];
  const su2double v = rhoInv*sol[2];
  const su2double w = rhoInv*sol[3];

  const su2double totalEnergy  = rhoInv*sol[4];
  const su2double staticEnergy = totalEnergy - 0.5*(u*u + v*v + w*w);

  /*--- Compute the Cartesian gradients of the velocities and static energy
        in this integration point and also the divergence of the velocity. ---*/
  const su2double dudx = rhoInv*(solGradCart[1][0] - u*solGradCart[0][0]);
  const su2double dudy = rhoInv*(solGradCart[1][1] - u*solGradCart[0][1]);
  const su2double dudz = rhoInv*(solGradCart[1][2] - u*solGradCart[0][2]);

  const su2double dvdx = rhoInv*(solGradCart[2][0] - v*solGradCart[0][0]);
  const su2double dvdy = rhoInv*(solGradCart[2][1] - v*solGradCart[0][1]);
  const su2double dvdz = rhoInv*(solGradCart[2][2] - v*solGradCart[0][2]);

  const su2double dwdx = rhoInv*(solGradCart[3][0] - w*solGradCart[0][0]);
  const su2double dwdy = rhoInv*(solGradCart[3][1] - w*solGradCart[0][1]);
  const su2double dwdz = rhoInv*(solGradCart[3][2] - w*solGradCart[0][2]);

  const su2double dStaticEnergyDx = rhoInv*(solGradCart[4][0]
                                  -         totalEnergy*solGradCart[0][0])
                                  - u*dudx - v*dvdx - w*dwdx;
  const su2double dStaticEnergyDy = rhoInv*(solGradCart[4][1]
                                  -         totalEnergy*solGradCart[0][1])
                                  - u*dudy - v*dvdy - w*dwdy;
  const su2double dStaticEnergyDz = rhoInv*(solGradCart[4][2]
                                  -         totalEnergy*solGradCart[0][2])
                                  - u*dudz - v*dvdz - w*dwdz;

  const su2double divVel = dudx + dvdy + dwdz;

  /*--- Compute the laminar viscosity. ---*/
  fluidModel->SetTDStateRhoe(sol[0], staticEnergy);
  const su2double viscosityLam = fluidModel->GetLaminarViscosity();

  /*--- Compute the eddy viscosity, if needed. ---*/
  su2double viscosityTurb = 0.0;
  if( sgsModelUsed )
    viscosityTurb = sgsModel->ComputeEddyViscosity3D(sol[0], dudx, dudy, dudz,
                                                      dvdx, dvdy, dvdz, dwdx,
                                                      dwdy, dwdz, lenScaleLES,
                                                      wallDist);

  /* Compute the total viscosity and heat conductivity. Note that the heat
     conductivity is divided by the Cv, because gradients of internal energy
     are computed and not temperature. */
  viscosity = viscosityLam + viscosityTurb;
  kOverCv   = viscosityLam*factHeatFluxLam + viscosityTurb*factHeatFluxTurb;

  /*--- Set the value of the second viscosity and compute the divergence
        term in the viscous normal stresses. ---*/
  const su2double lambda     = -TWO3*viscosity;
  const su2double lamDivTerm =  lambda*divVel;

  /*--- Compute the viscous stress tensor and minus the heatflux vector.
        The heat flux vector is multiplied by factHeatFlux, such that the
        case of a prescribed heat flux is treated correctly. ---*/
  const su2double tauxx = 2.0*viscosity*dudx + lamDivTerm;
  const su2double tauyy = 2.0*viscosity*dvdy + lamDivTerm;
  const su2double tauzz = 2.0*viscosity*dwdz + lamDivTerm;

  const su2double tauxy = viscosity*(dudy + dvdx);
  const su2double tauxz = viscosity*(dudz + dwdx);
  const su2double tauyz = viscosity*(dvdz + dwdy);

  const su2double qx = factHeatFlux*kOverCv*dStaticEnergyDx;
  const su2double qy = factHeatFlux*kOverCv*dStaticEnergyDy;
  const su2double qz = factHeatFlux*kOverCv*dStaticEnergyDz;

  /* Compute the unscaled normal vector. */
  const su2double nx = normal[0]*normal[3];
  const su2double ny = normal[1]*normal[3];
  const su2double nz = normal[2]*normal[3];

  /*--- Compute the viscous normal flux. Note that the energy flux get a
        contribution from both the prescribed and the computed heat flux.
        At least one of these terms is zero. ---*/
  normalFlux[0] = 0.0;
  normalFlux[1] = tauxx*nx + tauxy*ny + tauxz*nz;
  normalFlux[2] = tauxy*nx + tauyy*ny + tauyz*nz;
  normalFlux[3] = tauxz*nx + tauyz*ny + tauzz*nz;
  normalFlux[4] = normal[3]*heatFlux
                + (u*tauxx + v*tauxy + w*tauxz + qx)*nx
                + (u*tauxy + v*tauyy + w*tauyz + qy)*ny
                + (u*tauxz + v*tauyz + w*tauzz + qz)*nz;
}

void CFEMDGNSSolver::PenaltyTermsFluxFace(const unsigned short indFaceChunk,
                                            const unsigned short nInt,
                                            const unsigned short nPad,
                                            const su2double      *solInt0,
                                            const su2double      *solInt1,
                                            const su2double      *viscosityInt0,
                                            const su2double      *viscosityInt1,
                                            const su2double      *kOverCvInt0,
                                            const su2double      *kOverCvInt1,
                                            const su2double      constPenFace,
                                            const su2double      lenScale0,
                                            const su2double      lenScale1,
                                            const su2double      *metricNormalsFace,
                                                  su2double      *penaltyFluxes) {
  SU2_ZONE_SCOPED

  /* Constant ratio of the second viscosity and the viscosity itself. */
  const su2double lambdaOverMu = -TWO3;

  /* The eigenvalues of the viscous Jacobian, scaled by the kinematic viscosity,
     are 1.0, 2.0 + lambdaOverMu and kOverCv/Mu. The last is variable due to the
     possible presence of an eddy viscosity, but the first two are constant and
     the maximum can be determined. */
  const su2double radOverNuTerm = max(1.0, 2.0+lambdaOverMu);

  /*--- Make a distinction between 2D and 3D for efficiency. ---*/
  switch ( nDim ) {
    case 2: {

      /* 2D simulation. Loop over the integration points to compute
         the penalty fluxes. */
      for(unsigned short i=0; i<nInt; ++i) {

        /* Easier storage of the variables for this integration point. */
        const unsigned short offPointer = nPad*i + nVar*indFaceChunk;
        const su2double *sol0   = solInt0 + offPointer;
        const su2double *sol1   = solInt1 + offPointer;
        const su2double *normal = metricNormalsFace + i*(nDim+1);
        su2double       *flux   = penaltyFluxes + offPointer;

        /* Determine the ratio of kOverCv and mu for both sides and compute the
           spectral radius of the viscous terms, scaled by kinematic viscosity. */
        const unsigned short ind = indFaceChunk*nInt + i;
        const su2double factHeatFlux0 = kOverCvInt0[ind]/viscosityInt0[ind];
        const su2double factHeatFlux1 = kOverCvInt1[ind]/viscosityInt1[ind];

        const su2double radOverNu0 = max(radOverNuTerm, factHeatFlux0);
        const su2double radOverNu1 = max(radOverNuTerm, factHeatFlux1);

        /* Compute the kinematic viscosities of both sides. Multiply it by
           constPenFace and divide by the length scale. */
        const su2double nu0 = constPenFace*viscosityInt0[ind]/(lenScale0*sol0[0]);
        const su2double nu1 = constPenFace*viscosityInt1[ind]/(lenScale1*sol1[0]);

        /* Compute the penalty parameter of this face as the maximum of the
           penalty parameter from both sides. Multiply by the area to obtain the
           correct expression. */
        const su2double pen0 = radOverNu0*nu0;
        const su2double pen1 = radOverNu1*nu1;

        const su2double penFace = normal[2]*max(pen0, pen1);

        /* Compute the penalty flux, where it is assumed that the normal points from
           side 0 to side 1. */
        flux[0] = penFace*(sol0[0] - sol1[0]);
        flux[1] = penFace*(sol0[1] - sol1[1]);
        flux[2] = penFace*(sol0[2] - sol1[2]);
        flux[3] = penFace*(sol0[3] - sol1[3]);
      }

      break;
    }

    /*----------------------------------------------------------------------*/

    case 3: {

      /* 3D simulation. Loop over the integration points to compute
         the penalty fluxes. */
      for(unsigned short i=0; i<nInt; ++i) {

        /* Easier storage of the variables for this integration point. */
        const unsigned short offPointer = nPad*i + nVar*indFaceChunk;
        const su2double *sol0   = solInt0 + offPointer;
        const su2double *sol1   = solInt1 + offPointer;
        const su2double *normal = metricNormalsFace + i*(nDim+1);
        su2double       *flux   = penaltyFluxes + offPointer;

        /* Determine the ratio of kOverCv and mu for both sides and compute the
           spectral radius of the viscous terms, scaled by kinematic viscosity. */
        const unsigned short ind = indFaceChunk*nInt + i;
        const su2double factHeatFlux0 = kOverCvInt0[ind]/viscosityInt0[ind];
        const su2double factHeatFlux1 = kOverCvInt1[ind]/viscosityInt1[ind];

        const su2double radOverNu0 = max(radOverNuTerm, factHeatFlux0);
        const su2double radOverNu1 = max(radOverNuTerm, factHeatFlux1);

        /* Compute the kinematic viscosities of both sides. Multiply it by
           constPenFace and divide by the length scale. */
        const su2double nu0 = constPenFace*viscosityInt0[ind]/(lenScale0*sol0[0]);
        const su2double nu1 = constPenFace*viscosityInt1[ind]/(lenScale1*sol1[0]);

        /* Compute the penalty parameter of this face as the maximum of the
           penalty parameter from both sides. Multiply by the area to obtain the
           correct expression. */
        const su2double pen0 = radOverNu0*nu0;
        const su2double pen1 = radOverNu1*nu1;

        const su2double penFace = normal[3]*max(pen0, pen1);

        /* Compute the penalty flux, where it is assumed that the normal points from
           side 0 to side 1. */
        flux[0] = penFace*(sol0[0] - sol1[0]);
        flux[1] = penFace*(sol0[1] - sol1[1]);
        flux[2] = penFace*(sol0[2] - sol1[2]);
        flux[3] = penFace*(sol0[3] - sol1[3]);
        flux[4] = penFace*(sol0[4] - sol1[4]);
      }

      break;
    }
  }
}

void CFEMDGNSSolver::SymmetrizingFluxesFace(const unsigned short indFaceChunk,
                                              const unsigned short nInt,
                                              const unsigned short nPad,
                                              const su2double      *solInt0,
                                              const su2double      *solInt1,
                                              const su2double      *viscosityInt0,
                                              const su2double      *viscosityInt1,
                                              const su2double      *kOverCvInt0,
                                              const su2double      *kOverCvInt1,
                                              const su2double      *metricNormalsFace,
                                                    su2double      *symmFluxes) {
  SU2_ZONE_SCOPED

  /* Constant ratio of the second viscosity and the viscosity itself. */
  const su2double lambdaOverMu = -TWO3;

  /*--- Set two factors such that either the original or the transposed diffusion
        tensor is taken in the symmetrizing fluxes. ---*/

  /* Use the following line for the original formulation. */
  const su2double alpha = lambdaOverMu;

  /* Use the following line for the transposed formulation. */
  //const su2double alpha = 1.0;

  /* Other constants, which appear in the symmetrizing fluxes. */
  const su2double beta     = lambdaOverMu + 1.0 - alpha;
  const su2double alphaP1  = alpha + 1.0;
  const su2double lambdaP1 = lambdaOverMu + 1.0;

  /* Make a distinction between two and three space dimensions
     in order to have the most efficient code. */
  switch( nDim ) {

    case 2: {

      /*--- 2D simulation. Loop over the number of integration points
            of the face. ---*/
      for(unsigned short i=0; i<nInt; ++i) {

        /* Easier storage of the variables for this integration point. */
        const unsigned short offPointer = nPad*i + nVar*indFaceChunk;
        const su2double *sol0   = solInt0 + offPointer;
        const su2double *sol1   = solInt1 + offPointer;
        const su2double *normal = metricNormalsFace + i*(nDim+1);

        su2double *flux = symmFluxes + i*nDim*nPad + nVar*indFaceChunk;

         /* Determine the difference in conservative variables. Multiply these
           differences by the length of the normal vector to obtain the correct
           dimensions for the symmetrizing fluxes. */
        const su2double dSol[] = {normal[2]*(sol0[0] - sol1[0]),
                                  normal[2]*(sol0[1] - sol1[1]),
                                  normal[2]*(sol0[2] - sol1[2]),
                                  normal[2]*(sol0[3] - sol1[3])};

        /*--- Compute the terms that occur in the symmetrizing fluxes
              for state 0 and state 1. ---*/
        const unsigned short ind = indFaceChunk*nInt + i;

        const su2double densityInv0 = 1.0/sol0[0],             densityInv1 = 1.0/sol1[0];
        const su2double etot0 = densityInv0*sol0[3],           etot1 = densityInv1*sol1[3];
        const su2double nu0 = densityInv0*viscosityInt0[ind],  nu1 = densityInv1*viscosityInt1[ind];
        const su2double kScal0 = densityInv0*kOverCvInt0[ind], kScal1 = densityInv1*kOverCvInt1[ind];

        const su2double vel0[] = {densityInv0*sol0[1], densityInv0*sol0[2]};
        const su2double vel1[] = {densityInv1*sol1[1], densityInv1*sol1[2]};

        const su2double velNorm0 = vel0[0]*normal[0] + vel0[1]*normal[1];
        const su2double velNorm1 = vel1[0]*normal[0] + vel1[1]*normal[1];

        const su2double velSquared0 = vel0[0]*vel0[0] + vel0[1]*vel0[1];
        const su2double velSquared1 = vel1[0]*vel1[0] + vel1[1]*vel1[1];

        /*--- Compute the average of the terms that occur in the symmetrizing
              fluxes. The average of the left and right terms is taken, rather
              than the terms evaluated at the average state, because the viscous
              fluxes are also computed as the average of the fluxes and not the
              fluxes of the averaged state. ---*/
        const su2double nuAvg    = 0.5*(nu0    + nu1);
        const su2double kScalAvg = 0.5*(kScal0 + kScal1);
        const su2double nuVelSquaredAvg     = 0.5*(nu0*velSquared0 + nu1*velSquared1);
        const su2double nuVelNormAve        = 0.5*(nu0*velNorm0    + nu1*velNorm1);
        const su2double kScalEminVelSquaredAve = 0.5*(kScal0*(etot0-velSquared0)
                                               +      kScal1*(etot1-velSquared1));

        const su2double nuVelAvg[] = {0.5*(nu0*vel0[0] + nu1*vel1[0]),
                                      0.5*(nu0*vel0[1] + nu1*vel1[1])};
        const su2double kScalVelAvg[] = {0.5*(kScal0*vel0[0] + kScal1*vel1[0]),
                                         0.5*(kScal0*vel0[1] + kScal1*vel1[1])};
        const su2double nuVelVelAvg[] = {0.5*(nu0*vel0[0]*velNorm0 + nu1*vel1[0]*velNorm1),
                                         0.5*(nu0*vel0[1]*velNorm0 + nu1*vel1[1]*velNorm1)};

        /*--- Abbreviations to make the flux computations a bit more efficient. ---*/
        const su2double abv1 = normal[0]  *dSol[1] + normal[1]  *dSol[2];
        const su2double abv2 = nuVelAvg[0]*dSol[1] + nuVelAvg[1]*dSol[2];

        const su2double abv2kScal = kScalVelAvg[0]*dSol[1] + kScalVelAvg[1]*dSol[2];

        const su2double abv3 = beta*(nuAvg*abv1 - nuVelNormAve*dSol[0]);
        const su2double abv4 = kScalAvg*dSol[3] - abv2kScal
                             - kScalEminVelSquaredAve*dSol[0] + abv2;

        /*--- Compute the symmetrizing fluxes in x-direction. ---*/
        flux[0] = 0.0;
        flux[1] = abv3 + alphaP1*normal[0]*(nuAvg*dSol[1] - nuVelAvg[0]*dSol[0]);
        flux[2] = nuAvg*(normal[0]*dSol[2] + alpha*normal[1]*dSol[1])
                - (normal[0]*nuVelAvg[1] + alpha*normal[1]*nuVelAvg[0])*dSol[0];
        flux[3] = normal[0]*abv4
                - (lambdaP1*nuVelVelAvg[0] + nuVelSquaredAvg*normal[0])*dSol[0]
                + alpha*nuVelNormAve*dSol[1] + beta*nuVelAvg[0]*abv1;

        /*--- Compute the symmetrizing fluxes in y-direction. */
        flux = flux + nPad;
        flux[0] = 0.0;
        flux[1] = nuAvg*(normal[1]*dSol[1] + alpha*normal[0]*dSol[2])
                - (normal[1]*nuVelAvg[0] + alpha*normal[0]*nuVelAvg[1])*dSol[0];
        flux[2] = abv3 + alphaP1*normal[1]*(nuAvg*dSol[2] - nuVelAvg[1]*dSol[0]);
        flux[3] = normal[1]*abv4
                - (lambdaP1*nuVelVelAvg[1] + nuVelSquaredAvg*normal[1])*dSol[0]
                + alpha*nuVelNormAve*dSol[2] + beta*nuVelAvg[1]*abv1;
      }

      break;
    }

    /*------------------------------------------------------------------------*/

    case 3: {

      /*--- 3D simulation. Loop over the number of integration points
            of the face. ---*/
      for(unsigned short i=0; i<nInt; ++i) {

        /* Easier storage of the variables for this integration point. */
        const unsigned short offPointer = nPad*i + nVar*indFaceChunk;
        const su2double *sol0   = solInt0 + offPointer;
        const su2double *sol1   = solInt1 + offPointer;
        const su2double *normal = metricNormalsFace + i*(nDim+1);

        su2double *flux = symmFluxes + i*nDim*nPad + nVar*indFaceChunk;

        /* Determine the difference in conservative variables. Multiply these
           differences by the length of the normal vector to obtain the correct
           dimensions for the symmetrizing fluxes. */
        const su2double dSol[] = {normal[3]*(sol0[0] - sol1[0]),
                                  normal[3]*(sol0[1] - sol1[1]),
                                  normal[3]*(sol0[2] - sol1[2]),
                                  normal[3]*(sol0[3] - sol1[3]),
                                  normal[3]*(sol0[4] - sol1[4])};

        /*--- Compute the terms that occur in the symmetrizing fluxes
              for state 0 and state 1. ---*/
        const unsigned short ind = indFaceChunk*nInt + i;

        const su2double densityInv0 = 1.0/sol0[0],             densityInv1 = 1.0/sol1[0];
        const su2double etot0 = densityInv0*sol0[4],           etot1 = densityInv1*sol1[4];
        const su2double nu0 = densityInv0*viscosityInt0[ind],  nu1 = densityInv1*viscosityInt1[ind];
        const su2double kScal0 = densityInv0*kOverCvInt0[ind], kScal1 = densityInv1*kOverCvInt1[ind];

        const su2double vel0[] = {densityInv0*sol0[1], densityInv0*sol0[2], densityInv0*sol0[3]};
        const su2double vel1[] = {densityInv1*sol1[1], densityInv1*sol1[2], densityInv1*sol1[3]};

        const su2double velNorm0 = vel0[0]*normal[0] + vel0[1]*normal[1] + vel0[2]*normal[2];
        const su2double velNorm1 = vel1[0]*normal[0] + vel1[1]*normal[1] + vel1[2]*normal[2];

        const su2double velSquared0 = vel0[0]*vel0[0] + vel0[1]*vel0[1] + vel0[2]*vel0[2];
        const su2double velSquared1 = vel1[0]*vel1[0] + vel1[1]*vel1[1] + vel1[2]*vel1[2];

        /*--- Compute the average of the terms that occur in the symmetrizing
              fluxes. The average of the left and right terms is taken, rather
              than the terms evaluated at the average state, because the viscous
              fluxes are also computed as the average of the fluxes and not the
              fluxes of the averaged state. ---*/
        const su2double nuAvg    = 0.5*(nu0    + nu1);
        const su2double kScalAvg = 0.5*(kScal0 + kScal1);
        const su2double nuVelSquaredAvg     = 0.5*(nu0*velSquared0 + nu1*velSquared1);
        const su2double nuVelNormAve        = 0.5*(nu0*velNorm0    + nu1*velNorm1);
        const su2double kScalEminVelSquaredAve = 0.5*(kScal0*(etot0-velSquared0)
                                               +      kScal1*(etot1-velSquared1));

        const su2double nuVelAvg[] = {0.5*(nu0*vel0[0] + nu1*vel1[0]),
                                      0.5*(nu0*vel0[1] + nu1*vel1[1]),
                                      0.5*(nu0*vel0[2] + nu1*vel1[2])};
        const su2double kScalVelAvg[] = {0.5*(kScal0*vel0[0] + kScal1*vel1[0]),
                                         0.5*(kScal0*vel0[1] + kScal1*vel1[1]),
                                         0.5*(kScal0*vel0[2] + kScal1*vel1[2])};
        const su2double nuVelVelAvg[] = {0.5*(nu0*vel0[0]*velNorm0 + nu1*vel1[0]*velNorm1),
                                         0.5*(nu0*vel0[1]*velNorm0 + nu1*vel1[1]*velNorm1),
                                         0.5*(nu0*vel0[2]*velNorm0 + nu1*vel1[2]*velNorm1)};

        /*--- Abbreviations to make the flux computations a bit more efficient. ---*/
        const su2double abv1 = normal[0]  *dSol[1] + normal[1]  *dSol[2] + normal[2]  *dSol[3];
        const su2double abv2 = nuVelAvg[0]*dSol[1] + nuVelAvg[1]*dSol[2] + nuVelAvg[2]*dSol[3];

        const su2double abv2kScal = kScalVelAvg[0]*dSol[1] + kScalVelAvg[1]*dSol[2]
                                  + kScalVelAvg[2]*dSol[3];

        const su2double abv3 = beta*(nuAvg*abv1 - nuVelNormAve*dSol[0]);
        const su2double abv4 = kScalAvg*dSol[4] - abv2kScal
                             - kScalEminVelSquaredAve*dSol[0] + abv2;

        /*--- Compute the symmetrizing fluxes in x-direction. ---*/
        flux[0] = 0.0;
        flux[1] = abv3 + alphaP1*normal[0]*(nuAvg*dSol[1] - nuVelAvg[0]*dSol[0]);
        flux[2] = nuAvg*(normal[0]*dSol[2] + alpha*normal[1]*dSol[1])
                - (normal[0]*nuVelAvg[1] + alpha*normal[1]*nuVelAvg[0])*dSol[0];
        flux[3] = nuAvg*(normal[0]*dSol[3] + alpha*normal[2]*dSol[1])
                - (normal[0]*nuVelAvg[2] + alpha*normal[2]*nuVelAvg[0])*dSol[0];
        flux[4] = normal[0]*abv4
                - (lambdaP1*nuVelVelAvg[0] + nuVelSquaredAvg*normal[0])*dSol[0]
                + alpha*nuVelNormAve*dSol[1] + beta*nuVelAvg[0]*abv1;

        /*--- Compute the symmetrizing fluxes in y-direction. ---*/
        flux    = flux + nPad;
        flux[0] = 0.0;
        flux[1] = nuAvg*(normal[1]*dSol[1] + alpha*normal[0]*dSol[2])
                - (normal[1]*nuVelAvg[0] + alpha*normal[0]*nuVelAvg[1])*dSol[0];
        flux[2] = abv3 + alphaP1*normal[1]*(nuAvg*dSol[2] - nuVelAvg[1]*dSol[0]);
        flux[3] = nuAvg*(normal[1]*dSol[3] + alpha*normal[2]*dSol[2])
                - (normal[1]*nuVelAvg[2] + alpha*normal[2]*nuVelAvg[1])*dSol[0];
        flux[4] = normal[1]*abv4
                - (lambdaP1*nuVelVelAvg[1] + nuVelSquaredAvg*normal[1])*dSol[0]
                + alpha*nuVelNormAve*dSol[2] + beta*nuVelAvg[1]*abv1;

        /*--- Compute the symmetrizing fluxes in z-direction. ---*/
        flux    = flux + nPad;
        flux[0] = 0.0;
        flux[1] = nuAvg*(normal[2]*dSol[1] + alpha*normal[0]*dSol[3])
                - (normal[2]*nuVelAvg[0] + alpha*normal[0]*nuVelAvg[2])*dSol[0];
        flux[2] = nuAvg*(normal[2]*dSol[2] + alpha*normal[1]*dSol[3])
                - (normal[2]*nuVelAvg[1] + alpha*normal[1]*nuVelAvg[2])*dSol[0];
        flux[3] = abv3 + alphaP1*normal[2]*(nuAvg*dSol[3] - nuVelAvg[2]*dSol[0]);
        flux[4] = normal[2]*abv4
                - (lambdaP1*nuVelVelAvg[2] + nuVelSquaredAvg*normal[2])*dSol[0]
                + alpha*nuVelNormAve*dSol[3] + beta*nuVelAvg[2]*abv1;
      }

      break;
    }
  }
}

void CFEMDGNSSolver::TransformSymmetrizingFluxes(const unsigned short indFaceChunk,
                                                   const unsigned short nInt,
                                                   const unsigned short nPad,
                                                   const su2double      halfTheta,
                                                   const su2double      *symmFluxes,
                                                   const su2double      *weights,
                                                   const su2double      *metricCoorFace,
                                                         su2double      *paramFluxes) {
  SU2_ZONE_SCOPED

  /*--- Transform the fluxes, such that they must be multiplied with the
        gradients w.r.t. the parametric coordinates rather than the
        Cartesian coordinates of the basis functions. This involves the
        multiplication with the metric terms. Also multiply the fluxes with
        their integration weights and -theta/2. The parameter theta is the
        parameter in the Interior Penalty formulation, the factor 1/2 comes in
        from the averaging and the minus sign is from the convention that the
        viscous fluxes come with a minus sign in this code. ---*/

  /* Make a distinction between two and three space dimensions
     in order to have the most efficient code. */
  switch( nDim ) {

    case 2: {
      /* Two-dimensional computation. Loop over the integration
         points to correct the fluxes. */
      for(unsigned short i=0; i<nInt; ++i) {

        /* Easier storage of the location where the the fluxes
           are stored for this integration point as well as an
           abbreviation for the integration weights time halfTheta. */
        const unsigned short offPointer = i*nDim*nPad + indFaceChunk*nVar;
        const su2double *fluxX =  symmFluxes + offPointer;
        const su2double *fluxY =  fluxX + nPad;
        const su2double wTheta = -halfTheta*weights[i];
        su2double *paramFlux   =  paramFluxes + offPointer;

        /* Compute the modified metric terms. */
        const su2double *metricTerms = metricCoorFace + 4*i;   // The 4 is nDim*nDim;
        const su2double drdx = wTheta*metricTerms[0];
        const su2double drdy = wTheta*metricTerms[1];
        const su2double dsdx = wTheta*metricTerms[2];
        const su2double dsdy = wTheta*metricTerms[3];

        /* Parametric fluxes in r-direction. */
        paramFlux[0] = fluxX[0]*drdx + fluxY[0]*drdy;
        paramFlux[1] = fluxX[1]*drdx + fluxY[1]*drdy;
        paramFlux[2] = fluxX[2]*drdx + fluxY[2]*drdy;
        paramFlux[3] = fluxX[3]*drdx + fluxY[3]*drdy;

        /* Parametric fluxes in s-direction. */
        paramFlux    = paramFlux + nPad;
        paramFlux[0] = fluxX[0]*dsdx + fluxY[0]*dsdy;
        paramFlux[1] = fluxX[1]*dsdx + fluxY[1]*dsdy;
        paramFlux[2] = fluxX[2]*dsdx + fluxY[2]*dsdy;
        paramFlux[3] = fluxX[3]*dsdx + fluxY[3]*dsdy;
      }

      break;
    }

    case 3: {
      /* Three-dimensional computation. Loop over the integration
         points to correct the fluxes. */
      for(unsigned short i=0; i<nInt; ++i) {

        /* Easier storage of the location where the the fluxes
           are stored for this integration point as well as an
           abbreviation for the integration weights time halfTheta. */
        const unsigned short offPointer = i*nDim*nPad + indFaceChunk*nVar;
        const su2double *fluxX =  symmFluxes + offPointer;
        const su2double *fluxY =  fluxX + nPad;
        const su2double *fluxZ =  fluxY + nPad;
        const su2double wTheta = -halfTheta*weights[i];
        su2double *paramFlux   =  paramFluxes + offPointer;

        /* Compute the modified metric terms. */
        const su2double *metricTerms = metricCoorFace + 9*i;   // The 9 is nDim*nDim;
        const su2double drdx = wTheta*metricTerms[0];
        const su2double drdy = wTheta*metricTerms[1];
        const su2double drdz = wTheta*metricTerms[2];

        const su2double dsdx = wTheta*metricTerms[3];
        const su2double dsdy = wTheta*metricTerms[4];
        const su2double dsdz = wTheta*metricTerms[5];

        const su2double dtdx = wTheta*metricTerms[6];
        const su2double dtdy = wTheta*metricTerms[7];
        const su2double dtdz = wTheta*metricTerms[8];

        /* Parametric fluxes in r-direction. */
        paramFlux[0] = fluxX[0]*drdx + fluxY[0]*drdy + fluxZ[0]*drdz;
        paramFlux[1] = fluxX[1]*drdx + fluxY[1]*drdy + fluxZ[1]*drdz;
        paramFlux[2] = fluxX[2]*drdx + fluxY[2]*drdy + fluxZ[2]*drdz;
        paramFlux[3] = fluxX[3]*drdx + fluxY[3]*drdy + fluxZ[3]*drdz;
        paramFlux[4] = fluxX[4]*drdx + fluxY[4]*drdy + fluxZ[4]*drdz;

        /* Parametric fluxes in s-direction. */
        paramFlux    = paramFlux + nPad;
        paramFlux[0] = fluxX[0]*dsdx + fluxY[0]*dsdy + fluxZ[0]*dsdz;
        paramFlux[1] = fluxX[1]*dsdx + fluxY[1]*dsdy + fluxZ[1]*dsdz;
        paramFlux[2] = fluxX[2]*dsdx + fluxY[2]*dsdy + fluxZ[2]*dsdz;
        paramFlux[3] = fluxX[3]*dsdx + fluxY[3]*dsdy + fluxZ[3]*dsdz;
        paramFlux[4] = fluxX[4]*dsdx + fluxY[4]*dsdy + fluxZ[4]*dsdz;

        /* Parametric fluxes in t-direction. */
        paramFlux    = paramFlux + nPad;
        paramFlux[0] = fluxX[0]*dtdx + fluxY[0]*dtdy + fluxZ[0]*dtdz;
        paramFlux[1] = fluxX[1]*dtdx + fluxY[1]*dtdy + fluxZ[1]*dtdz;
        paramFlux[2] = fluxX[2]*dtdx + fluxY[2]*dtdy + fluxZ[2]*dtdz;
        paramFlux[3] = fluxX[3]*dtdx + fluxY[3]*dtdy + fluxZ[3]*dtdz;
        paramFlux[4] = fluxX[4]*dtdx + fluxY[4]*dtdy + fluxZ[4]*dtdz;
      }

      break;
    }
  }
}

void CFEMDGNSSolver::BC_Euler_Wall(CConfig                  *config,
                                     const unsigned long      surfElemBeg,
                                     const unsigned long      surfElemEnd,
                                     const CSurfaceElementFEM *surfElem,
                                     su2double                *resFaces,
                                     CNumerics                *convNumerics,
                                     su2double                *workArray){
  SU2_ZONE_SCOPED

  /* Initialization of the counter in resFaces. */
  unsigned long indResFaces = 0;

  /* Determine the number of faces that are treated simultaneously
     in the matrix products to obtain good gemm performance. */
  const unsigned short nPadInput  = config->GetSizeMatMulPadding();
  const unsigned short nFaceSimul = nPadInput/nVar;

  /* Determine the minimum padded size in the matrix multiplications, which
     corresponds to 64 byte alignment. */
  const unsigned short nPadMin = 64/sizeof(passivedouble);

  /*--- Loop over the requested range of surface faces. Multiple faces
        are treated simultaneously to improve the performance of the matrix
        multiplications. As a consequence, the update of the counter l
        happens at the end of this loop section. ---*/
  for(unsigned long l=surfElemBeg; l<surfElemEnd;) {

    /* Determine the end index for this chunk of faces and the padded
       N value in the gemm computations. */
    unsigned long lEnd;
    unsigned short ind, llEnd, nPad;

    MetaDataChunkOfElem(surfElem, l, surfElemEnd, nFaceSimul,
                        nPadMin, lEnd, ind, llEnd, nPad);

    /*--- Get the information from the standard element, which is the same
          for all the faces in the chunks considered. ---*/
    const unsigned short nInt = standardBoundaryFacesSol[ind].GetNIntegration();

    /*--- Set the pointers for the local arrays. ---*/
    su2double *solIntL = workArray;
    su2double *solIntR = solIntL + nPad*nInt;
    su2double *work    = solIntR + nPad*nInt;

    /* Compute the left states in the integration points of the chunk of
       faces. The array workarray is used as temporary storage inside the
       function LeftStatesIntegrationPointsBoundaryFace. */
    LeftStatesIntegrationPointsBoundaryFace(config, llEnd, nPad, &surfElem[l],
                                            work, solIntL);

    /* Compute the right state by applying the inviscid wall BC's. */
    BoundaryStatesEulerWall(config, llEnd, nPad, &surfElem[l],
                              solIntL, solIntR);

    /* The remainder of the boundary treatment is the same for all
       boundary conditions (except the symmetry plane). */
    ViscousBoundaryFacesBCTreatment(config, convNumerics, llEnd, nPad,
                                    0.0, false, 0.0, false, &surfElem[l],
                                    solIntL, solIntR, work, resFaces,
                                    indResFaces, nullptr);

    /* Update the value of the counter l to the end index of the
       current chunk. */
    l = lEnd;
  }
}

void CFEMDGNSSolver::BC_Far_Field(CConfig                  *config,
                                    const unsigned long      surfElemBeg,
                                    const unsigned long      surfElemEnd,
                                    const CSurfaceElementFEM *surfElem,
                                    su2double                *resFaces,
                                    CNumerics                *convNumerics,
                                    su2double                *workArray){
  SU2_ZONE_SCOPED

  /* Initialization of the counter in resFaces. */
  unsigned long indResFaces = 0;

  /* Determine the number of faces that are treated simultaneously
     in the matrix products to obtain good gemm performance. */
  const unsigned short nPadInput  = config->GetSizeMatMulPadding();
  const unsigned short nFaceSimul = nPadInput/nVar;

  /* Determine the minimum padded size in the matrix multiplications, which
     corresponds to 64 byte alignment. */
  const unsigned short nPadMin = 64/sizeof(passivedouble);

  /*--- Loop over the requested range of surface faces. Multiple faces
        are treated simultaneously to improve the performance of the matrix
        multiplications. As a consequence, the update of the counter l
        happens at the end of this loop section. ---*/
  for(unsigned long l=surfElemBeg; l<surfElemEnd;) {

    /* Determine the end index for this chunk of faces and the padded
       N value in the gemm computations. */
    unsigned long lEnd;
    unsigned short ind, llEnd, nPad;

    MetaDataChunkOfElem(surfElem, l, surfElemEnd, nFaceSimul,
                        nPadMin, lEnd, ind, llEnd, nPad);

    /*--- Get the information from the standard element, which is the same
          for all the faces in the chunks considered. ---*/
    const unsigned short nInt = standardBoundaryFacesSol[ind].GetNIntegration();

    /*--- Set the pointers for the local arrays. ---*/
    su2double *solIntL = workArray;
    su2double *solIntR = solIntL + nPad*nInt;
    su2double *work    = solIntR + nPad*nInt;

    /* Compute the left states in the integration points of the chunk of
       faces. The array workarray is used as temporary storage inside the
       function LeftStatesIntegrationPointsBoundaryFace. */
    LeftStatesIntegrationPointsBoundaryFace(config, llEnd, nPad, &surfElem[l],
                                            work, solIntL);

    /* Set the right state in the integration points to the free stream value. */
    for(unsigned short ll=0; ll<llEnd; ++ll) {
      const unsigned short llNVar = ll*nVar;
      for(unsigned short i=0; i<nInt; ++i) {
        su2double *ur = solIntR + i*nPad + llNVar;
        for(unsigned short j=0; j<nVar; ++j)
          ur[j] = consVarFreeStream[j];
      }
    }

    /* The remainder of the boundary treatment is the same for all
       boundary conditions (except the symmetry plane). */
    ViscousBoundaryFacesBCTreatment(config, convNumerics, llEnd, nPad,
                                    0.0, false, 0.0, false, &surfElem[l],
                                    solIntL, solIntR, work, resFaces,
                                    indResFaces, nullptr);

    /* Update the value of the counter l to the end index of the
       current chunk. */
    l = lEnd;
  }
}

void CFEMDGNSSolver::BC_Sym_Plane(CConfig                  *config,
                                    const unsigned long      surfElemBeg,
                                    const unsigned long      surfElemEnd,
                                    const CSurfaceElementFEM *surfElem,
                                    su2double                *resFaces,
                                    CNumerics                *convNumerics,
                                    su2double                *workArray){
  SU2_ZONE_SCOPED

  /* Initialization of the counter in resFaces. */
  unsigned long indResFaces = 0;

  /* Determine the number of faces that are treated simultaneously
     in the matrix products to obtain good gemm performance. */
  const unsigned short nPadInput  = config->GetSizeMatMulPadding();
  const unsigned short nFaceSimul = nPadInput/nVar;

  /* Determine the minimum padded size in the matrix multiplications, which
     corresponds to 64 byte alignment. */
  const unsigned short nPadMin = 64/sizeof(passivedouble);

  /*--- Loop over the requested range of surface faces. Multiple faces
        are treated simultaneously to improve the performance of the matrix
        multiplications. As a consequence, the update of the counter l
        happens at the end of this loop section. ---*/
  for(unsigned long l=surfElemBeg; l<surfElemEnd;) {

    /*--------------------------------------------------------------------------*/
    /*--- Step 1: Initialization and computation of the left states.         ---*/
    /*--------------------------------------------------------------------------*/

    /* Determine the end index for this chunk of faces and the padded
       N value in the gemm computations. */
    unsigned long lEnd;
    unsigned short ind, llEnd, nPad;

    MetaDataChunkOfElem(surfElem, l, surfElemEnd, nFaceSimul,
                        nPadMin, lEnd, ind, llEnd, nPad);

    /*--- Get the information from the standard element, which is the same
          for all the faces in the chunks considered. ---*/
    const unsigned short nInt         = standardBoundaryFacesSol[ind].GetNIntegration();
    const unsigned short nDOFsElem    = standardBoundaryFacesSol[ind].GetNDOFsElem();
    const su2double     *derBasisElem = standardBoundaryFacesSol[ind].GetMatDerBasisElemIntegration();

    /*--- Set the pointers for the local arrays. ---*/
    su2double *solIntL      = workArray;
    su2double *solIntR      = solIntL + nPad*nInt;
    su2double *viscosityInt = solIntR + nPad*nInt;
    su2double *kOverCvInt   = viscosityInt + llEnd*nInt;
    su2double *gradSolInt   = kOverCvInt   + llEnd*nInt;
    su2double *fluxes       = gradSolInt   + nPad*nInt*nDim;
    su2double *viscFluxes   = fluxes       + nPad*max(nInt*nDim, (int) nDOFsElem);

    /* Compute the left states in the integration points of this chunk of
       faces.  Use fluxes as a temporary storage array. */
    LeftStatesIntegrationPointsBoundaryFace(config, llEnd, nPad, &surfElem[l],
                                            fluxes, solIntL);

    /*-----------------------------------------------------------------------*/
    /*--- Step 2: Computation of the gradients of the conservative        ---*/
    /*---         variables w.r.t. the parametric coordinates.            ---*/
    /*-----------------------------------------------------------------------*/

    /* Set the pointer solElem to fluxes, just for readability. It is a temporary
       storage of the solution of the elements, such that the gradients can be
       computed efficiently. */
    su2double *solElem = fluxes;

    /* Loop over the faces of the chunk to set the conservative variables
       in the appropriate sequence. */
    for(unsigned long ll=l; ll<lEnd; ++ll) {
      const unsigned short llRel  = ll - l;
      const unsigned short llNVar = llRel*nVar;

      /* Determine the time level of the boundary face, which is equal
         to the time level of the adjacent element. */
      const unsigned long  elemID    = surfElem[ll].volElemID;
      const unsigned short timeLevel = volElem[elemID].timeLevel;

      /* Determine the offset that must be applied to access the correct data for
         the adjacent element in the working vector of the solution. This is a
         boundary face, which has the same time level as the adjacent element. */
      const unsigned long offset = volElem[elemID].offsetDOFsSolLocal
                                 - volElem[elemID].offsetDOFsSolThisTimeLevel;

      /* Loop over the DOFs of the element and copy the solution. */
      for(unsigned short i=0; i<nDOFsElem; ++i) {
        const su2double *solDOF = vecWorkSolDOFs[timeLevel].data()
                                + nVar*(surfElem[ll].doFsSolElement[i] - offset);
        for(unsigned short mm=0; mm<nVar; ++mm)
          solElem[nPad*i+llNVar+mm] = solDOF[mm];
      }
    }

    /* Compute the left gradients in the integration points. Call the general
       function to carry out the matrix product. */
    blasFunctions->Gemm(nInt*nDim, nPad, nDOFsElem, derBasisElem, solElem, gradSolInt, config);

    /*-----------------------------------------------------------------------*/
    /*--- Step 3: Computation of the viscous fluxes in the integration    ---*/
    /*---         points.                                                 ---*/
    /*-----------------------------------------------------------------------*/

    /* Determine the offset between r- and -s-derivatives, which is also the
       offset between s- and t-derivatives. */
    const unsigned short offDeriv = nPad*nInt;

    /* Loop over the faces of the chunk. */
    for(unsigned long ll=l; ll<lEnd; ++ll) {
      const unsigned short llRel  = ll - l;
      const unsigned short llNVar = llRel*nVar;

      /* Compute the length scale for the LES of the adjacent element. */
      const unsigned long  elemID = surfElem[ll].volElemID;
      const unsigned short iind   = volElem[elemID].indStandardElement;

      unsigned short nPoly = standardElementsSol[iind].GetNPoly();
      if(nPoly == 0) nPoly = 1;

      const su2double lenScaleLES = volElem[elemID].lenScale/nPoly;

      /* Easier storage of the wall distance array for this surface element. */
      const su2double *wallDistance = surfElem[ll].wallDistance.data();

      /* Make a distinction between two and three space dimensions
         in order to have the most efficient code. */
      switch( nDim ) {

        case 2: {

          /*--- 2D simulation. Loop over the integration points to apply the
                symmetry condition and to compute the viscous normal fluxes. This
                is done in the same loop, because the gradients in the right
                integration points are constructed using the symmetry boundary
                condition. ---*/
          for(unsigned short i=0; i<nInt; ++i) {

            /* Easier storage of the left and right solution and the normals
               for this integration point. */
            const unsigned short pointerOffset = nPad*i + llNVar;
            const su2double *ul      = solIntL + pointerOffset;
                  su2double *ur      = solIntR + pointerOffset;
            const su2double *normals = surfElem[ll].metricNormalsFace.data() + i*(nDim+1);

            /* Compute twice the normal component of the momentum variables. The
               factor 2 comes from the fact that the velocity must be mirrored. */
            const su2double rVn = 2.0*(ul[1]*normals[0] + ul[2]*normals[1]);

            /* Set the right state. Note that the total energy of the right state is
               identical to the left state, because the magnitude of the velocity
               remains the same. */
            ur[0] = ul[0];
            ur[1] = ul[1] - rVn*normals[0];
            ur[2] = ul[2] - rVn*normals[1];
            ur[3] = ul[3];

            /* Easier storage of the metric terms and left gradients of this
               integration point. */
            const su2double *metricTerms = surfElem[ll].metricCoorDerivFace.data()
                                         + i*nDim*nDim;
            const su2double *dULDr       = gradSolInt + pointerOffset;
            const su2double *dULDs       = dULDr + offDeriv;

            /* Easier storage of the metric terms in this integration point. */
            const su2double drdx = metricTerms[0];
            const su2double drdy = metricTerms[1];
            const su2double dsdx = metricTerms[2];
            const su2double dsdy = metricTerms[3];

            /* Compute the Cartesian gradients of the left solution. */
            su2double ulGradCart[4][2];
            ulGradCart[0][0] = dULDr[0]*drdx + dULDs[0]*dsdx;
            ulGradCart[1][0] = dULDr[1]*drdx + dULDs[1]*dsdx;
            ulGradCart[2][0] = dULDr[2]*drdx + dULDs[2]*dsdx;
            ulGradCart[3][0] = dULDr[3]*drdx + dULDs[3]*dsdx;

            ulGradCart[0][1] = dULDr[0]*drdy + dULDs[0]*dsdy;
            ulGradCart[1][1] = dULDr[1]*drdy + dULDs[1]*dsdy;
            ulGradCart[2][1] = dULDr[2]*drdy + dULDs[2]*dsdy;
            ulGradCart[3][1] = dULDr[3]*drdy + dULDs[3]*dsdy;

            /* Determine the normal gradients of all variables. */
            su2double ulGradNorm[4];
            ulGradNorm[0] = ulGradCart[0][0]*normals[0] + ulGradCart[0][1]*normals[1];
            ulGradNorm[1] = ulGradCart[1][0]*normals[0] + ulGradCart[1][1]*normals[1];
            ulGradNorm[2] = ulGradCart[2][0]*normals[0] + ulGradCart[2][1]*normals[1];
            ulGradNorm[3] = ulGradCart[3][0]*normals[0] + ulGradCart[3][1]*normals[1];

            /* For the construction of the gradients of the right solution, also
               the Cartesian gradients and the normal gradient of the normal
               momentum is needed. This is computed below. */
            su2double gradCartNormMomL[2];
            gradCartNormMomL[0] = ulGradCart[1][0]*normals[0] + ulGradCart[2][0]*normals[1];
            gradCartNormMomL[1] = ulGradCart[1][1]*normals[0] + ulGradCart[2][1]*normals[1];

            const su2double gradNormNormMomL = ulGradNorm[1]*normals[0] + ulGradNorm[2]*normals[1];

            /* Abbreviate twice the normal vector. */
            const su2double tnx = 2.0*normals[0], tny = 2.0*normals[1];

            /*--- Construct the gradients of the right solution. The tangential
                  gradients of the normal momentum and normal gradients of the other
                  variables, density, energy and tangential momentum, must be negated.
                  For the common situation that the symmetry plane coincides with an
                  x- or y-plane this boils down to a multiplication by -1 or +1,
                  depending on the variable and gradient. However, the implementation
                  below is valid for an arbitrary orientation of the symmetry plane. ---*/
            su2double urGradCart[4][2];
            urGradCart[0][0] = ulGradCart[0][0] - tnx*ulGradNorm[0];
            urGradCart[1][0] = ulGradCart[1][0] - tnx*ulGradNorm[1] - tnx*gradCartNormMomL[0] + tnx*tnx*gradNormNormMomL;
            urGradCart[2][0] = ulGradCart[2][0] - tnx*ulGradNorm[2] - tny*gradCartNormMomL[0] + tnx*tny*gradNormNormMomL;
            urGradCart[3][0] = ulGradCart[3][0] - tnx*ulGradNorm[3];

            urGradCart[0][1] = ulGradCart[0][1] - tny*ulGradNorm[0];
            urGradCart[1][1] = ulGradCart[1][1] - tny*ulGradNorm[1] - tnx*gradCartNormMomL[1] + tny*tnx*gradNormNormMomL;
            urGradCart[2][1] = ulGradCart[2][1] - tny*ulGradNorm[2] - tny*gradCartNormMomL[1] + tny*tny*gradNormNormMomL;
            urGradCart[3][1] = ulGradCart[3][1] - tny*ulGradNorm[3];

            /*--- Compute the viscous fluxes of the left and right state and average
                  them to compute the correct viscous flux for a symmetry boundary. ---*/
            const su2double wallDist = wallDistance ? wallDistance[i] : 0.0;
            su2double viscFluxL[4], viscFluxR[4];
            su2double viscosity, kOverCv;

            ViscousNormalFluxIntegrationPoint2D(ur, urGradCart, normals, 0.0, 1.0,
                                                 wallDist, lenScaleLES, viscosity,
                                                 kOverCv, viscFluxR);
            ViscousNormalFluxIntegrationPoint2D(ul, ulGradCart, normals, 0.0, 1.0,
                                                 wallDist, lenScaleLES, viscosity,
                                                 kOverCv, viscFluxL);
            viscosityInt[nInt*llRel+i] = viscosity;
            kOverCvInt[nInt*llRel+i]   = kOverCv;

            su2double *viscNormalFlux = viscFluxes + pointerOffset;
            viscNormalFlux[0] = 0.5*(viscFluxL[0] + viscFluxR[0]);
            viscNormalFlux[1] = 0.5*(viscFluxL[1] + viscFluxR[1]);
            viscNormalFlux[2] = 0.5*(viscFluxL[2] + viscFluxR[2]);
            viscNormalFlux[3] = 0.5*(viscFluxL[3] + viscFluxR[3]);
          }

          break;
        }

        /*--------------------------------------------------------------------*/

        case 3: {

          /*--- 3D simulation. Loop over the integration points to apply the
                symmetry condition and to compute the viscous normal fluxes. This
                is done in the same loop, because the gradients in the right
                integration points are constructed using the symmetry boundary
                condition. ---*/
          for(unsigned short i=0; i<nInt; ++i) {

            /* Easier storage of the left and right solution and the normals
               for this integration point. */
            const unsigned short pointerOffset = nPad*i + llNVar;
            const su2double *ul      = solIntL + pointerOffset;
                  su2double *ur      = solIntR + pointerOffset;
            const su2double *normals = surfElem[ll].metricNormalsFace.data() + i*(nDim+1);

            /* Compute twice the normal component of the momentum variables. The
               factor 2 comes from the fact that the velocity must be mirrored. */
            const su2double rVn = 2.0*(ul[1]*normals[0] + ul[2]*normals[1] + ul[3]*normals[2]);

            /* Set the right state. Note that the total energy of the right state is
               identical to the left state, because the magnitude of the velocity
               remains the same. */
            ur[0] = ul[0];
            ur[1] = ul[1] - rVn*normals[0];
            ur[2] = ul[2] - rVn*normals[1];
            ur[3] = ul[3] - rVn*normals[2];
            ur[4] = ul[4];

            /* Easier storage of the metric terms and left gradients of this
               integration point. */
            const su2double *metricTerms = surfElem[ll].metricCoorDerivFace.data()
                                         + i*nDim*nDim;
            const su2double *dULDr       = gradSolInt + pointerOffset;
            const su2double *dULDs       = dULDr + offDeriv;
            const su2double *dULDt       = dULDs + offDeriv;

            /* Easier storage of the metric terms in this integration point. */
            const su2double drdx = metricTerms[0];
            const su2double drdy = metricTerms[1];
            const su2double drdz = metricTerms[2];

            const su2double dsdx = metricTerms[3];
            const su2double dsdy = metricTerms[4];
            const su2double dsdz = metricTerms[5];

            const su2double dtdx = metricTerms[6];
            const su2double dtdy = metricTerms[7];
            const su2double dtdz = metricTerms[8];

            /* Compute the Cartesian gradients of the left solution. */
            su2double ulGradCart[5][3];
            ulGradCart[0][0] = dULDr[0]*drdx + dULDs[0]*dsdx + dULDt[0]*dtdx;
            ulGradCart[1][0] = dULDr[1]*drdx + dULDs[1]*dsdx + dULDt[1]*dtdx;
            ulGradCart[2][0] = dULDr[2]*drdx + dULDs[2]*dsdx + dULDt[2]*dtdx;
            ulGradCart[3][0] = dULDr[3]*drdx + dULDs[3]*dsdx + dULDt[3]*dtdx;
            ulGradCart[4][0] = dULDr[4]*drdx + dULDs[4]*dsdx + dULDt[4]*dtdx;

            ulGradCart[0][1] = dULDr[0]*drdy + dULDs[0]*dsdy + dULDt[0]*dtdy;
            ulGradCart[1][1] = dULDr[1]*drdy + dULDs[1]*dsdy + dULDt[1]*dtdy;
            ulGradCart[2][1] = dULDr[2]*drdy + dULDs[2]*dsdy + dULDt[2]*dtdy;
            ulGradCart[3][1] = dULDr[3]*drdy + dULDs[3]*dsdy + dULDt[3]*dtdy;
            ulGradCart[4][1] = dULDr[4]*drdy + dULDs[4]*dsdy + dULDt[4]*dtdy;

            ulGradCart[0][2] = dULDr[0]*drdz + dULDs[0]*dsdz + dULDt[0]*dtdz;
            ulGradCart[1][2] = dULDr[1]*drdz + dULDs[1]*dsdz + dULDt[1]*dtdz;
            ulGradCart[2][2] = dULDr[2]*drdz + dULDs[2]*dsdz + dULDt[2]*dtdz;
            ulGradCart[3][2] = dULDr[3]*drdz + dULDs[3]*dsdz + dULDt[3]*dtdz;
            ulGradCart[4][2] = dULDr[4]*drdz + dULDs[4]*dsdz + dULDt[4]*dtdz;

            /* Determine the normal gradients of all variables. */
            su2double ulGradNorm[5];
            ulGradNorm[0] = ulGradCart[0][0]*normals[0] + ulGradCart[0][1]*normals[1] + ulGradCart[0][2]*normals[2];
            ulGradNorm[1] = ulGradCart[1][0]*normals[0] + ulGradCart[1][1]*normals[1] + ulGradCart[1][2]*normals[2];
            ulGradNorm[2] = ulGradCart[2][0]*normals[0] + ulGradCart[2][1]*normals[1] + ulGradCart[2][2]*normals[2];
            ulGradNorm[3] = ulGradCart[3][0]*normals[0] + ulGradCart[3][1]*normals[1] + ulGradCart[3][2]*normals[2];
            ulGradNorm[4] = ulGradCart[4][0]*normals[0] + ulGradCart[4][1]*normals[1] + ulGradCart[4][2]*normals[2];

            /* For the construction of the gradients of the right solution, also
               the Cartesian gradients and the normal gradient of the normal
               momentum is needed. This is computed below. */
            su2double gradCartNormMomL[3];
            gradCartNormMomL[0] = ulGradCart[1][0]*normals[0] + ulGradCart[2][0]*normals[1] + ulGradCart[3][0]*normals[2];
            gradCartNormMomL[1] = ulGradCart[1][1]*normals[0] + ulGradCart[2][1]*normals[1] + ulGradCart[3][1]*normals[2];
            gradCartNormMomL[2] = ulGradCart[1][2]*normals[0] + ulGradCart[2][2]*normals[1] + ulGradCart[3][2]*normals[2];

            const su2double gradNormNormMomL = ulGradNorm[1]*normals[0]
                                             + ulGradNorm[2]*normals[1]
                                             + ulGradNorm[3]*normals[2];

            /* Abbreviate twice the normal vector. */
            const su2double tnx = 2.0*normals[0], tny = 2.0*normals[1], tnz = 2.0*normals[2];

            /*--- Construct the gradients of the right solution. The tangential
                  gradients of the normal momentum and normal gradients of the other
                  variables, density, energy and tangential momentum, must be negated.
                  For the common situation that the symmetry plane coincides with an
                  x-, y- or z-plane this boils down to a multiplication by -1 or +1,
                  depending on the variable and gradient. However, the implementation
                  below is valid for an arbitrary orientation of the symmetry plane. ---*/
            su2double urGradCart[5][3];
            urGradCart[0][0] = ulGradCart[0][0] - tnx*ulGradNorm[0];
            urGradCart[1][0] = ulGradCart[1][0] - tnx*ulGradNorm[1] - tnx*gradCartNormMomL[0] + tnx*tnx*gradNormNormMomL;
            urGradCart[2][0] = ulGradCart[2][0] - tnx*ulGradNorm[2] - tny*gradCartNormMomL[0] + tnx*tny*gradNormNormMomL;
            urGradCart[3][0] = ulGradCart[3][0] - tnx*ulGradNorm[3] - tnz*gradCartNormMomL[0] + tnx*tnz*gradNormNormMomL;
            urGradCart[4][0] = ulGradCart[4][0] - tnx*ulGradNorm[4];

            urGradCart[0][1] = ulGradCart[0][1] - tny*ulGradNorm[0];
            urGradCart[1][1] = ulGradCart[1][1] - tny*ulGradNorm[1] - tnx*gradCartNormMomL[1] + tny*tnx*gradNormNormMomL;
            urGradCart[2][1] = ulGradCart[2][1] - tny*ulGradNorm[2] - tny*gradCartNormMomL[1] + tny*tny*gradNormNormMomL;
            urGradCart[3][1] = ulGradCart[3][1] - tny*ulGradNorm[3] - tnz*gradCartNormMomL[1] + tny*tnz*gradNormNormMomL;
            urGradCart[4][1] = ulGradCart[4][1] - tny*ulGradNorm[4];

            urGradCart[0][2] = ulGradCart[0][2] - tnz*ulGradNorm[0];
            urGradCart[1][2] = ulGradCart[1][2] - tnz*ulGradNorm[1] - tnx*gradCartNormMomL[2] + tnz*tnx*gradNormNormMomL;
            urGradCart[2][2] = ulGradCart[2][2] - tnz*ulGradNorm[2] - tny*gradCartNormMomL[2] + tnz*tny*gradNormNormMomL;
            urGradCart[3][2] = ulGradCart[3][2] - tnz*ulGradNorm[3] - tnz*gradCartNormMomL[2] + tnz*tnz*gradNormNormMomL;
            urGradCart[4][2] = ulGradCart[4][2] - tnz*ulGradNorm[4];

            /*--- Compute the viscous fluxes of the left and right state and average
                  them to compute the correct viscous flux for a symmetry boundary. ---*/
            const su2double wallDist = wallDistance ? wallDistance[i] : 0.0;
            su2double viscFluxL[5], viscFluxR[5];
            su2double viscosity, kOverCv;

            ViscousNormalFluxIntegrationPoint3D(ur, urGradCart, normals, 0.0, 1.0,
                                                 wallDist, lenScaleLES, viscosity,
                                                 kOverCv, viscFluxR);
            ViscousNormalFluxIntegrationPoint3D(ul, ulGradCart, normals, 0.0, 1.0,
                                                 wallDist, lenScaleLES, viscosity,
                                                 kOverCv, viscFluxL);
            viscosityInt[nInt*llRel+i] = viscosity;
            kOverCvInt[nInt*llRel+i]   = kOverCv;

            su2double *viscNormalFlux = viscFluxes + pointerOffset;
            viscNormalFlux[0] = 0.5*(viscFluxL[0] + viscFluxR[0]);
            viscNormalFlux[1] = 0.5*(viscFluxL[1] + viscFluxR[1]);
            viscNormalFlux[2] = 0.5*(viscFluxL[2] + viscFluxR[2]);
            viscNormalFlux[3] = 0.5*(viscFluxL[3] + viscFluxR[3]);
            viscNormalFlux[4] = 0.5*(viscFluxL[4] + viscFluxR[4]);
          }

          break;
        }
      }
    }

    /* The remainder of the boundary condition treatment is the same for all
       types of boundary conditions, including the symmetry plane. The function
       ResidualViscousBoundaryFace will carry out this task. */
    ResidualViscousBoundaryFace(config, convNumerics, llEnd, nPad, &surfElem[l],
                                solIntL, solIntR, gradSolInt, fluxes, viscFluxes,
                                viscosityInt, kOverCvInt, resFaces, indResFaces);

    /* Update the value of the counter l to the end index of the
       current chunk. */
    l = lEnd;
  }
}

void CFEMDGNSSolver::BC_Supersonic_Outlet(CConfig                  *config,
                                            const unsigned long      surfElemBeg,
                                            const unsigned long      surfElemEnd,
                                            const CSurfaceElementFEM *surfElem,
                                            su2double                *resFaces,
                                            CNumerics                *convNumerics,
                                            su2double                *workArray){
  SU2_ZONE_SCOPED

  /* Initialization of the counter in resFaces. */
  unsigned long indResFaces = 0;

  /* Determine the number of faces that are treated simultaneously
     in the matrix products to obtain good gemm performance. */
  const unsigned short nPadInput  = config->GetSizeMatMulPadding();
  const unsigned short nFaceSimul = nPadInput/nVar;

  /* Determine the minimum padded size in the matrix multiplications, which
     corresponds to 64 byte alignment. */
  const unsigned short nPadMin = 64/sizeof(passivedouble);

  /*--- Loop over the requested range of surface faces. Multiple faces
        are treated simultaneously to improve the performance of the matrix
        multiplications. As a consequence, the update of the counter l
        happens at the end of this loop section. ---*/
  for(unsigned long l=surfElemBeg; l<surfElemEnd;) {

    /* Determine the end index for this chunk of faces and the padded
       N value in the gemm computations. */
    unsigned long lEnd;
    unsigned short ind, llEnd, nPad;

    MetaDataChunkOfElem(surfElem, l, surfElemEnd, nFaceSimul,
                        nPadMin, lEnd, ind, llEnd, nPad);

    /*--- Get the information from the standard element, which is the same
          for all the faces in the chunks considered. ---*/
    const unsigned short nInt = standardBoundaryFacesSol[ind].GetNIntegration();

    /*--- Set the pointers for the local arrays. ---*/
    su2double *solIntL = workArray;
    su2double *solIntR = solIntL + nPad*nInt;
    su2double *work    = solIntR + nPad*nInt;

    /* Compute the left states in the integration points of the chunk of
       faces. The array workarray is used as temporary storage inside the
       function LeftStatesIntegrationPointsBoundaryFace. */
    LeftStatesIntegrationPointsBoundaryFace(config, llEnd, nPad, &surfElem[l],
                                            work, solIntL);

    /* Set the right state in the integration points to the left state, i.e.
       no boundary condition is applied for a supersonic outlet. */
    for(unsigned short mm=0; mm<(nPad*nInt); ++mm)
      solIntR[mm] = solIntL[mm];

    /* The remainder of the boundary treatment is the same for all
       boundary conditions (except the symmetry plane). */
    ViscousBoundaryFacesBCTreatment(config, convNumerics, llEnd, nPad,
                                    0.0, false, 0.0, false, &surfElem[l],
                                    solIntL, solIntR, work, resFaces,
                                    indResFaces, nullptr);

    /* Update the value of the counter l to the end index of the
       current chunk. */
    l = lEnd;
  }
}

void CFEMDGNSSolver::BC_Inlet(CConfig                  *config,
                                const unsigned long      surfElemBeg,
                                const unsigned long      surfElemEnd,
                                const CSurfaceElementFEM *surfElem,
                                su2double                *resFaces,
                                CNumerics                *convNumerics,
                                unsigned short           marker,
                                su2double                *workArray) {
  SU2_ZONE_SCOPED

  /* Initialization of the counter in resFaces. */
  unsigned long indResFaces = 0;

  /* Determine the number of faces that are treated simultaneously
     in the matrix products to obtain good gemm performance. */
  const unsigned short nPadInput  = config->GetSizeMatMulPadding();
  const unsigned short nFaceSimul = nPadInput/nVar;

  /* Determine the minimum padded size in the matrix multiplications, which
     corresponds to 64 byte alignment. */
  const unsigned short nPadMin = 64/sizeof(passivedouble);

  /*--- Loop over the requested range of surface faces. Multiple faces
        are treated simultaneously to improve the performance of the matrix
        multiplications. As a consequence, the update of the counter l
        happens at the end of this loop section. ---*/
  for(unsigned long l=surfElemBeg; l<surfElemEnd;) {

    /* Determine the end index for this chunk of faces and the padded
       N value in the gemm computations. */
    unsigned long lEnd;
    unsigned short ind, llEnd, nPad;

    MetaDataChunkOfElem(surfElem, l, surfElemEnd, nFaceSimul,
                        nPadMin, lEnd, ind, llEnd, nPad);

    /*--- Get the information from the standard element, which is the same
          for all the faces in the chunks considered. ---*/
    const unsigned short nInt = standardBoundaryFacesSol[ind].GetNIntegration();

    /*--- Set the pointers for the local arrays. ---*/
    su2double *solIntL = workArray;
    su2double *solIntR = solIntL + nPad*nInt;
    su2double *work    = solIntR + nPad*nInt;

    /* Compute the left states in the integration points of the chunk of
       faces. The array workarray is used as temporary storage inside the
       function LeftStatesIntegrationPointsBoundaryFace. */
    LeftStatesIntegrationPointsBoundaryFace(config, llEnd, nPad, &surfElem[l],
                                            work, solIntL);

    /* Compute the right state by applying the subsonic inlet BC's. */
    BoundaryStatesInlet(config, llEnd, nPad, &surfElem[l], marker, solIntL, solIntR);

    /* The remainder of the boundary treatment is the same for all
       boundary conditions (except the symmetry plane). */
    ViscousBoundaryFacesBCTreatment(config, convNumerics, llEnd, nPad,
                                    0.0, false, 0.0, false, &surfElem[l],
                                    solIntL, solIntR, work, resFaces,
                                    indResFaces, nullptr);

    /* Update the value of the counter l to the end index of the
       current chunk. */
    l = lEnd;
  }
}

void CFEMDGNSSolver::BC_Outlet(CConfig                  *config,
                                 const unsigned long      surfElemBeg,
                                 const unsigned long      surfElemEnd,
                                 const CSurfaceElementFEM *surfElem,
                                 su2double                *resFaces,
                                 CNumerics                *convNumerics,
                                 unsigned short           marker,
                                 su2double                *workArray) {
  SU2_ZONE_SCOPED

  /* Initialization of the counter in resFaces. */
  unsigned long indResFaces = 0;

  /* Determine the number of faces that are treated simultaneously
     in the matrix products to obtain good gemm performance. */
  const unsigned short nPadInput  = config->GetSizeMatMulPadding();
  const unsigned short nFaceSimul = nPadInput/nVar;

  /* Determine the minimum padded size in the matrix multiplications, which
     corresponds to 64 byte alignment. */
  const unsigned short nPadMin = 64/sizeof(passivedouble);

  /*--- Loop over the requested range of surface faces. Multiple faces
        are treated simultaneously to improve the performance of the matrix
        multiplications. As a consequence, the update of the counter l
        happens at the end of this loop section. ---*/
  for(unsigned long l=surfElemBeg; l<surfElemEnd;) {

    /* Determine the end index for this chunk of faces and the padded
       N value in the gemm computations. */
    unsigned long lEnd;
    unsigned short ind, llEnd, nPad;

    MetaDataChunkOfElem(surfElem, l, surfElemEnd, nFaceSimul,
                        nPadMin, lEnd, ind, llEnd, nPad);

    /*--- Get the information from the standard element, which is the same
          for all the faces in the chunks considered. ---*/
    const unsigned short nInt = standardBoundaryFacesSol[ind].GetNIntegration();

    /*--- Set the pointers for the local arrays. ---*/
    su2double *solIntL = workArray;
    su2double *solIntR = solIntL + nPad*nInt;
    su2double *work    = solIntR + nPad*nInt;

    /* Compute the left states in the integration points of the chunk of
       faces. The array workarray is used as temporary storage inside the
       function LeftStatesIntegrationPointsBoundaryFace. */
    LeftStatesIntegrationPointsBoundaryFace(config, llEnd, nPad, &surfElem[l],
                                            work, solIntL);

    /* Compute the right state by applying the subsonic outlet BC's. */
    BoundaryStatesOutlet(config, llEnd, nPad, &surfElem[l], marker, solIntL, solIntR);

    /* The remainder of the boundary treatment is the same for all
       boundary conditions (except the symmetry plane). */
    ViscousBoundaryFacesBCTreatment(config, convNumerics, llEnd, nPad,
                                    0.0, false, 0.0, false, &surfElem[l],
                                    solIntL, solIntR, work, resFaces,
                                    indResFaces, nullptr);

    /* Update the value of the counter l to the end index of the
       current chunk. */
    l = lEnd;
  }
}

void CFEMDGNSSolver::BC_HeatFlux_Wall(CConfig                  *config,
                                        const unsigned long      surfElemBeg,
                                        const unsigned long      surfElemEnd,
                                        const CSurfaceElementFEM *surfElem,
                                        su2double                *resFaces,
                                        CNumerics                *convNumerics,
                                        unsigned short           marker,
                                        su2double                *workArray) {
  SU2_ZONE_SCOPED

  /* Set the factor for the wall velocity. For factWallVel = 0, the right state
     contains the wall velocity. For factWallVel = 1.0, the velocity of the
     right state is obtained by negating the interior velocity w.r.t. the
     velocity of the wall. */
  const su2double factWallVel = 0.0;
  // const su2double factWallVel = 1.0;

  /* Get the wall heat flux. */
  const string markerTag       = config->GetMarkerAllTagBound(marker);
  const su2double wallHeatFlux = config->GetWallHeatFlux(markerTag);

  /* Initialization of the counter in resFaces. */
  unsigned long indResFaces = 0;

  /* Determine the number of faces that are treated simultaneously
     in the matrix products to obtain good gemm performance. */
  const unsigned short nPadInput  = config->GetSizeMatMulPadding();
  const unsigned short nFaceSimul = nPadInput/nVar;

  /* Determine the minimum padded size in the matrix multiplications, which
     corresponds to 64 byte alignment. */
  const unsigned short nPadMin = 64/sizeof(passivedouble);

  /*--- Loop over the requested range of surface faces. Multiple faces
        are treated simultaneously to improve the performance of the matrix
        multiplications. As a consequence, the update of the counter l
        happens at the end of this loop section. ---*/
  for(unsigned long l=surfElemBeg; l<surfElemEnd;) {

    /* Determine the end index for this chunk of faces and the padded
       N value in the gemm computations. */
    unsigned long lEnd;
    unsigned short ind, llEnd, nPad;

    MetaDataChunkOfElem(surfElem, l, surfElemEnd, nFaceSimul,
                        nPadMin, lEnd, ind, llEnd, nPad);

    /*--- Get the information from the standard element, which is the same
          for all the faces in the chunks considered. ---*/
    const unsigned short nInt = standardBoundaryFacesSol[ind].GetNIntegration();

    /*--- Set the pointers for the local arrays. ---*/
    su2double *solIntL = workArray;
    su2double *solIntR = solIntL + nPad*nInt;
    su2double *work    = solIntR + nPad*nInt;

    /* Compute the left states in the integration points of the chunk of
       faces. The array workarray is used as temporary storage inside the
       function LeftStatesIntegrationPointsBoundaryFace. */
    LeftStatesIntegrationPointsBoundaryFace(config, llEnd, nPad, &surfElem[l],
                                            work, solIntL);

    /*--- Compute the right states. A distinction must be made whether or not
          all functions are used. ---*/
    if( boundaries[marker].wallModel ) {

      /*--- Wall functions are used to model the lower part of the boundary
            layer. Consequently, a slip boundary condition is used for the
            velocities and the skin friction and heat flux from the wall
            should drive the velocities towards the no-slip and prescribed
            heat flux. Therefore the right states for the actual flow solver
            can be computed using BoundaryStates_Euler_Wall. ---*/
      BoundaryStatesEulerWall(config, llEnd, nPad, &surfElem[l],
                                solIntL, solIntR);
    }
    else {

      /*--- Integration to the wall is used, so the no-slip condition is enforced,
            albeit weakly. Loop over the number of faces in this chunk and the
            number of integration points and apply the heat flux wall boundary
            conditions to compute the right state. There are two options. Either
            the velocity is negated or it is set to zero. Some experiments are
            needed to see which formulation gives better results. ---*/
      for(unsigned short ll=0; ll<llEnd; ++ll) {
        const unsigned long  lll    = l + ll;
        const unsigned short llNVar = ll*nVar;

        for(unsigned short i=0; i<nInt; ++i) {

          /* Easier storage of the grid velocity and the left and right solution
             for this integration point. */
          const su2double *gridVel = surfElem[lll].gridVelocities.data() + i*nDim;
          const su2double *ul      = solIntL + nPad*i + llNVar;
                su2double *ur      = solIntR + nPad*i + llNVar;

          /* Set the right state. The initial value of the total energy is the
             energy of the left state. Also compute the difference in kinetic
             energy between the left and right state. */
          ur[0]      = ul[0];
          ur[nDim+1] = ul[nDim+1];

          su2double densityInv = 1.0/ul[0];
          su2double diffKin    = 0.0;
          for(unsigned short iDim=0; iDim<nDim; ++iDim) {
            const su2double velL = densityInv*ul[iDim+1];
            const su2double dV   = factWallVel*(velL-gridVel[iDim]);
            const su2double velR = gridVel[iDim] - dV;

            ur[iDim+1] = ur[0]*velR;
            diffKin   += velL*velL - velR*velR;
          }

          /* As only the internal energy of ur is equal to ul, the difference
             in kinetic energy must be subtracted. */
          ur[nDim+1] -= 0.5*ur[0]*diffKin;
        }
      }
    }

    /* The remainder of the boundary treatment is the same for all
       boundary conditions (except the symmetry plane). */
    ViscousBoundaryFacesBCTreatment(config, convNumerics, llEnd, nPad,
                                    wallHeatFlux, true, 0.0, false,
                                    &surfElem[l], solIntL, solIntR,
                                    work, resFaces, indResFaces,
                                    boundaries[marker].wallModel);

    /* Update the value of the counter l to the end index of the
       current chunk. */
    l = lEnd;
  }
}

void CFEMDGNSSolver::BC_Isothermal_Wall(CConfig                  *config,
                                          const unsigned long      surfElemBeg,
                                          const unsigned long      surfElemEnd,
                                          const CSurfaceElementFEM *surfElem,
                                          su2double                *resFaces,
                                          CNumerics                *convNumerics,
                                          unsigned short           marker,
                                          su2double                *workArray) {
  SU2_ZONE_SCOPED

  /* Set the factor for the wall velocity. For factWallVel = 0, the right state
     contains the wall velocity. For factWallVel = 1.0, the velocity of the
     right state is obtained by negating the interior velocity w.r.t. the
     velocity of the wall. */
  const su2double factWallVel = 0.0;
  // const su2double factWallVel = 1.0;

  /* Get the wall temperature. */
  const string markerTag = config->GetMarkerAllTagBound(marker);
  const su2double tWall   = config->GetIsothermalTemperature(markerTag)/config->GetTemperatureRef();

  /* Compute the prescribed value of the energy (per unit mass). */
  const su2double gasConstant = config->GetGasConstantND();
  const su2double cv           = gasConstant/gammaMinusOne;
  const su2double staticEnergy = cv*tWall;

  /* Initialization of the counter in resFaces. */
  unsigned long indResFaces = 0;

  /* Determine the number of faces that are treated simultaneously
     in the matrix products to obtain good gemm performance. */
  const unsigned short nPadInput  = config->GetSizeMatMulPadding();
  const unsigned short nFaceSimul = nPadInput/nVar;

  /* Determine the minimum padded size in the matrix multiplications, which
     corresponds to 64 byte alignment. */
  const unsigned short nPadMin = 64/sizeof(passivedouble);

  /*--- Loop over the requested range of surface faces. Multiple faces
        are treated simultaneously to improve the performance of the matrix
        multiplications. As a consequence, the update of the counter l
        happens at the end of this loop section. ---*/
  for(unsigned long l=surfElemBeg; l<surfElemEnd;) {

    /* Determine the end index for this chunk of faces and the padded
       N value in the gemm computations. */
    unsigned long lEnd;
    unsigned short ind, llEnd, nPad;

    MetaDataChunkOfElem(surfElem, l, surfElemEnd, nFaceSimul,
                        nPadMin, lEnd, ind, llEnd, nPad);

    /*--- Get the information from the standard element, which is the same
          for all the faces in the chunks considered. ---*/
    const unsigned short nInt = standardBoundaryFacesSol[ind].GetNIntegration();

    /*--- Set the pointers for the local arrays. ---*/
    su2double *solIntL = workArray;
    su2double *solIntR = solIntL + nPad*nInt;
    su2double *work    = solIntR + nPad*nInt;

    /* Compute the left states in the integration points of the chunk of
       faces. The array workarray is used as temporary storage inside the
       function LeftStatesIntegrationPointsBoundaryFace. */
    LeftStatesIntegrationPointsBoundaryFace(config, llEnd, nPad, &surfElem[l],
                                            work, solIntL);

    /*--- Integration to the wall is used, so the no-slip condition is enforced,
          albeit weakly. Loop over the number of faces in this chunk and the
          number of integration points and apply the isothermal wall boundary
          conditions to compute the right state. There are two options. Either
          the velocity is negated or it is set to zero. Some experiments are
          needed to see which formulation gives better results. ---*/
    for(unsigned short ll=0; ll<llEnd; ++ll) {
      const unsigned long  lll    = l + ll;
      const unsigned short llNVar = ll*nVar;

      for(unsigned short i=0; i<nInt; ++i) {

         /* Easier storage of the grid velocity and the left and right solution
           for this integration point. */
        const su2double *gridVel = surfElem[lll].gridVelocities.data() + i*nDim;
        const su2double *ul      = solIntL + nPad*i + llNVar;
              su2double *ur      = solIntR + nPad*i + llNVar;

        /* Set the right state for the density and the momentum variables of the
           right state. Compute twice the possible kinetic energy. */
        ur[0] = ul[0];
        su2double densityInv = 1.0/ul[0];
        su2double kinEner    = 0.0;
        for(unsigned short iDim=0; iDim<nDim; ++iDim) {
          const su2double velL = densityInv*ul[iDim+1];
          const su2double dV   = factWallVel*(velL-gridVel[iDim]);
          const su2double velR = gridVel[iDim] - dV;

          ur[iDim+1] = ur[0]*velR;
          kinEner   += velR*velR;
        }

        /* Compute the total energy of the right state. */
        ur[nDim+1] = ur[0]*(staticEnergy + 0.5*kinEner);
      }
    }

    /* The remainder of the boundary treatment is the same for all
       boundary conditions (except the symmetry plane). */
    ViscousBoundaryFacesBCTreatment(config, convNumerics, llEnd, nPad,
                                    0.0, false, tWall, true,
                                    &surfElem[l], solIntL, solIntR,
                                    work, resFaces, indResFaces,
                                    boundaries[marker].wallModel);

    /* Update the value of the counter l to the end index of the
       current chunk. */
    l = lEnd;
  }
}

void CFEMDGNSSolver::BC_Riemann(CConfig                  *config,
                                  const unsigned long      surfElemBeg,
                                  const unsigned long      surfElemEnd,
                                  const CSurfaceElementFEM *surfElem,
                                  su2double                *resFaces,
                                  CNumerics                *convNumerics,
                                  unsigned short           marker,
                                  su2double                *workArray) {
  SU2_ZONE_SCOPED

  /* Initialization of the counter in resFaces. */
  unsigned long indResFaces = 0;

  /* Determine the number of faces that are treated simultaneously
     in the matrix products to obtain good gemm performance. */
  const unsigned short nPadInput  = config->GetSizeMatMulPadding();
  const unsigned short nFaceSimul = nPadInput/nVar;

  /* Determine the minimum padded size in the matrix multiplications, which
     corresponds to 64 byte alignment. */
  const unsigned short nPadMin = 64/sizeof(passivedouble);

  /*--- Loop over the requested range of surface faces. Multiple faces
        are treated simultaneously to improve the performance of the matrix
        multiplications. As a consequence, the update of the counter l
        happens at the end of this loop section. ---*/
  for(unsigned long l=surfElemBeg; l<surfElemEnd;) {

    /* Determine the end index for this chunk of faces and the padded
       N value in the gemm computations. */
    unsigned long lEnd;
    unsigned short ind, llEnd, nPad;

    MetaDataChunkOfElem(surfElem, l, surfElemEnd, nFaceSimul,
                        nPadMin, lEnd, ind, llEnd, nPad);

    /*--- Get the information from the standard element, which is the same
          for all the faces in the chunks considered. ---*/
    const unsigned short nInt = standardBoundaryFacesSol[ind].GetNIntegration();

    /*--- Set the pointers for the local arrays. ---*/
    su2double *solIntL = workArray;
    su2double *solIntR = solIntL + nPad*nInt;
    su2double *work    = solIntR + nPad*nInt;

    /* Compute the left states in the integration points of the chunk of
       faces. The array workarray is used as temporary storage inside the
       function LeftStatesIntegrationPointsBoundaryFace. */
    LeftStatesIntegrationPointsBoundaryFace(config, llEnd, nPad, &surfElem[l],
                                            work, solIntL);

    /* Compute the right state by applying the Riemann BC's. */
    BoundaryStatesRiemann(config, llEnd, nPad, &surfElem[l], marker, solIntL, solIntR);

    /* The remainder of the boundary treatment is the same for all
       boundary conditions (except the symmetry plane). */
    ViscousBoundaryFacesBCTreatment(config, convNumerics, llEnd, nPad,
                                    0.0, false, 0.0, false, &surfElem[l],
                                    solIntL, solIntR, work,
                                    resFaces, indResFaces, nullptr);

    /* Update the value of the counter l to the end index of the
       current chunk. */
    l = lEnd;
  }
}

void CFEMDGNSSolver::BC_Custom(CConfig                  *config,
                                 const unsigned long      surfElemBeg,
                                 const unsigned long      surfElemEnd,
                                 const CSurfaceElementFEM *surfElem,
                                 su2double                *resFaces,
                                 CNumerics                *convNumerics,
                                 su2double                *workArray) {
  SU2_ZONE_SCOPED

  /* Initialization of the counter in resFaces. */
  unsigned long indResFaces = 0;

  /* Determine the number of faces that are treated simultaneously
     in the matrix products to obtain good gemm performance. */
  const unsigned short nPadInput  = config->GetSizeMatMulPadding();
  const unsigned short nFaceSimul = nPadInput/nVar;

  /* Determine the minimum padded size in the matrix multiplications, which
     corresponds to 64 byte alignment. */
  const unsigned short nPadMin = 64/sizeof(passivedouble);

  /*--- Get the physical time if necessary. ---*/
  su2double time = 0.0;
  if (config->GetTimeMarching() != TimeMarching::STEADY) time = config->GetPhysicalTime();

  /*--- Loop over the requested range of surface faces. Multiple faces
        are treated simultaneously to improve the performance of the matrix
        multiplications. As a consequence, the update of the counter l
        happens at the end of this loop section. ---*/
  for(unsigned long l=surfElemBeg; l<surfElemEnd;) {

    /* Determine the end index for this chunk of faces and the padded
       N value in the gemm computations. */
    unsigned long lEnd;
    unsigned short ind, llEnd, nPad;

    MetaDataChunkOfElem(surfElem, l, surfElemEnd, nFaceSimul,
                        nPadMin, lEnd, ind, llEnd, nPad);

    /*--- Get the information from the standard element, which is the same
          for all the faces in the chunks considered. ---*/
    const unsigned short nInt = standardBoundaryFacesSol[ind].GetNIntegration();

    /*--- Set the pointers for the local arrays. ---*/
    su2double *solIntL = workArray;
    su2double *solIntR = solIntL + nPad*nInt;
    su2double *work    = solIntR + nPad*nInt;

    /* Compute the left states in the integration points of the chunk of
       faces. The array workarray is used as temporary storage inside the
       function LeftStatesIntegrationPointsBoundaryFace. */
    LeftStatesIntegrationPointsBoundaryFace(config, llEnd, nPad, &surfElem[l],
                                            work, solIntL);

    /* Check for a verification solution. */
    if( verificationSolution ) {

      /*--- Loop over the number of simultaneously treated faces and integration points
            to compute the right state for the boundary conditions. ---*/
      for(unsigned short ll=0; ll<llEnd; ++ll) {
        for(unsigned short i=0; i<nInt; ++i) {

          /* Determine the pointer to the coordinates of this integration
             point and the pointer to the solution and call the function
             GetBCState to determine the actual boundary state. */
          const su2double *coor = surfElem[ll+l].coorIntegrationPoints.data() + i*nDim;
          su2double *ur   = solIntR + nPad*i + ll*nVar;

          verificationSolution->GetBCState(coor, time, ur);
        }
      }
    }
    else {

      /* The user must specify the custom BC's here. */
      SU2_MPI::Error("Implement customized boundary conditions here.", CURRENT_FUNCTION);
    }


    /* The remainder of the boundary treatment is the same for all
       boundary conditions (except the symmetry plane). */
    ViscousBoundaryFacesBCTreatment(config, convNumerics, llEnd, nPad,
                                    0.0, false, 0.0, false, &surfElem[l],
                                    solIntL, solIntR, work,
                                    resFaces, indResFaces, nullptr);

    /* Update the value of the counter l to the end index of the
       current chunk. */
    l = lEnd;
  }
}

void CFEMDGNSSolver::ViscousBoundaryFacesBCTreatment(
                                       CConfig                  *config,
                                       CNumerics                *convNumerics,
                                       const unsigned short     nFaceSimul,
                                       const unsigned short     nPad,
                                       const su2double          wallHeatFlux,
                                       const bool               heatFluxPrescribed,
                                       const su2double          wallTemperature,
                                       const bool               temperaturePrescribed,
                                       const CSurfaceElementFEM *surfElem,
                                       const su2double          *solIntL,
                                       const su2double          *solIntR,
                                             su2double          *workArray,
                                             su2double          *resFaces,
                                             unsigned long      &indResFaces,
                                             CWallModel         *wallModel) {
  SU2_ZONE_SCOPED

  /*--- Get the information from the standard element, which is the same
        for all the faces in the chunks considered. ---*/
  const unsigned short ind       = surfElem[0].indStandardElement;
  const unsigned short nInt      = standardBoundaryFacesSol[ind].GetNIntegration();
  const unsigned short nDOFsElem = standardBoundaryFacesSol[ind].GetNDOFsElem();
  const su2double *derBasisElem  = standardBoundaryFacesSol[ind].GetMatDerBasisElemIntegration();

  /*--- Set the pointers for the local arrays. ---*/
  su2double *viscosityInt = workArray;
  su2double *kOverCvInt   = viscosityInt + nFaceSimul*nInt;
  su2double *gradSolInt   = kOverCvInt   + nFaceSimul*nInt;
  su2double *fluxes       = gradSolInt   + nPad*nInt*nDim;
  su2double *viscFluxes   = fluxes       + nPad*max(nInt*nDim, (int) nDOFsElem);

  /* Compute the viscous fluxes in the integration points of the faces that
     are treated simulaneously. Make a distinction between a wall function
     treatment and a standard computation of the viscous fluxes. */
  if( wallModel ) {
    WallTreatmentViscousFluxes(config, nFaceSimul, nPad, nInt, wallHeatFlux,
                               heatFluxPrescribed, wallTemperature,
                               temperaturePrescribed, surfElem, solIntL,
                               gradSolInt, viscFluxes, viscosityInt,
                               kOverCvInt, wallModel);
  }
  else {
    ComputeViscousFluxesBoundaryFaces(config, nFaceSimul, nPad, nInt, nDOFsElem,
                                      wallHeatFlux, heatFluxPrescribed,
                                      derBasisElem, surfElem, solIntL,
                                      fluxes, gradSolInt, viscFluxes,
                                      viscosityInt, kOverCvInt);
  }

  /* The remainder of the boundary condition treatment is the same for all
     types of boundary conditions, including the symmetry plane and the
     wall function treatment. The function ResidualViscousBoundaryFace will
     carry out this task. */

  ResidualViscousBoundaryFace(config, convNumerics, nFaceSimul, nPad, surfElem,
                              solIntL, solIntR, gradSolInt, fluxes, viscFluxes,
                              viscosityInt, kOverCvInt, resFaces, indResFaces);
}

void CFEMDGNSSolver::ComputeViscousFluxesBoundaryFaces(
                                       CConfig                  *config,
                                       const unsigned short     nFaceSimul,
                                       const unsigned short     nPad,
                                       const unsigned short     nInt,
                                       const unsigned short     nDOFsElem,
                                       const su2double          wallHeatFlux,
                                       const bool               heatFluxPrescribed,
                                       const su2double          *derBasisElem,
                                       const CSurfaceElementFEM *surfElem,
                                       const su2double          *solIntL,
                                             su2double          *solElem,
                                             su2double          *gradSolInt,
                                             su2double          *viscFluxes,
                                             su2double          *viscosityInt,
                                             su2double          *kOverCvInt) {
  SU2_ZONE_SCOPED

  /*---------------------------------------------------------------------------*/
  /*--- Step 1: Compute the gradients of the conservative variables in the  ---*/
  /*---         integration points of the faces.                            ---*/
  /*---------------------------------------------------------------------------*/

  /* Loop over the simultaneously treated faces to set the solution of the elements. */
  for(unsigned short l=0; l<nFaceSimul; ++l) {
    const unsigned short llNVar = l*nVar;

    /* Determine the offset that must be applied to access the correct data for
       this element in the working vector of the solution. Per definition the
       boundary face has the same time level as the adjacent element, hence
       offsetDOFsSolThisTimeLevel is used. */
    const unsigned long elemID     = surfElem[l].volElemID;
    const unsigned short timeLevel = volElem[elemID].timeLevel;
    const unsigned long offset     = volElem[elemID].offsetDOFsSolLocal
                                   - volElem[elemID].offsetDOFsSolThisTimeLevel;

    /* Loop over the DOFs of the element and copy the solution to the appropriate
       position in solElem. */
    const unsigned long *doFsElem = surfElem[l].doFsSolElement.data();
    for(unsigned short i=0; i<nDOFsElem; ++i) {
      const su2double *solDOF = vecWorkSolDOFs[timeLevel].data()
                              + nVar*(doFsElem[i] - offset);
      su2double       *sol    = solElem + nPad*i + llNVar;
      for(unsigned short mm=0; mm<nVar; ++mm)
        sol[mm] = solDOF[mm];
    }
  }

  /* Compute the gradients in the integration points. Call the general function to
     carry out the matrix product. */
  blasFunctions->Gemm(nInt*nDim, nPad, nDOFsElem, derBasisElem, solElem, gradSolInt, config);

  /*---------------------------------------------------------------------------*/
  /*--- Step 2: Compute the viscous normal fluxes in the integration points ---*/
  /*---         of the faces.                                               ---*/
  /*---------------------------------------------------------------------------*/

  /* Loop over the simultaneously treated faces. */
  for(unsigned short l=0; l<nFaceSimul; ++l) {

    /* Determine the ID of the adjacent element. */
    const unsigned long elemID = surfElem[l].volElemID;

    /* Call the general function to compute the viscous flux in normal
       direction for the face. */
    ViscousNormalFluxFace(&volElem[elemID], l, nInt, nPad, wallHeatFlux,
                          heatFluxPrescribed, solIntL, gradSolInt,
                          surfElem[l].metricCoorDerivFace.data(),
                          surfElem[l].metricNormalsFace.data(),
                          surfElem[l].wallDistance.data(),
                          viscFluxes, viscosityInt, kOverCvInt);
  }
}

void CFEMDGNSSolver::WallTreatmentViscousFluxes(
                                  CConfig                  *config,
                                  const unsigned short     nFaceSimul,
                                  const unsigned short     nPad,
                                  const unsigned short     nInt,
                                  const su2double          wallHeatFlux,
                                  const bool               heatFluxPrescribed,
                                  const su2double          wallTemperature,
                                  const bool               temperaturePrescribed,
                                  const CSurfaceElementFEM *surfElem,
                                  const su2double          *solIntL,
                                        su2double          *workArray,
                                        su2double          *viscFluxes,
                                        su2double          *viscosityInt,
                                        su2double          *kOverCvInt,
                                        CWallModel         *wallModel) {
  SU2_ZONE_SCOPED

  /* Loop over the simultaneously treated faces. */
  for(unsigned short l=0; l<nFaceSimul; ++l) {
    const unsigned short llNVar = l*nVar;

    /* Loop over the donors for this boundary face. */
    for(unsigned long j=0; j<surfElem[l].donorsWallFunction.size(); ++j) {

      /* Easier storage of the element ID of the donor and set the pointer
         where the solution of this element starts. Note that by construction
         the time level of the donor element is the same as the time level
         of the boundary face. */
      const unsigned long donorID    = surfElem[l].donorsWallFunction[j];
      const unsigned short timeLevel = volElem[donorID].timeLevel;
      const unsigned short nDOFsElem = volElem[donorID].nDOFsSol;
      const su2double *solDOFsElem   = vecWorkSolDOFs[timeLevel].data()
                                     + nVar*volElem[donorID].offsetDOFsSolThisTimeLevel;

      /* Determine the number of integration points for this donor and
         interpolate the solution for the corresponding exchange points. */
      const unsigned short nIntThisDonor = surfElem[l].nIntPerWallFunctionDonor[j+1]
                                         - surfElem[l].nIntPerWallFunctionDonor[j];

      blasFunctions->Gemm(nIntThisDonor, nVar, nDOFsElem, surfElem[l].matWallFunctionDonor[j].data(),
                          solDOFsElem, workArray, config);

      /* Loop over the integration points for this donor element. */
      for(unsigned short i=surfElem[l].nIntPerWallFunctionDonor[j];
                         i<surfElem[l].nIntPerWallFunctionDonor[j+1]; ++i) {

        /* Easier storage of the actual integration point. */
        const unsigned short ii = surfElem[l].intPerWallFunctionDonor[i];

        /* Determine the normal and the wall velocity for this integration point. */
        const su2double *normals = surfElem[l].metricNormalsFace.data() + ii*(nDim+1);
        const su2double *gridVel = surfElem[l].gridVelocities.data() + ii*nDim;

        /* Determine the velocities and pressure in the exchange point. */
        const su2double *solInt = workArray
                                + nVar*(i-surfElem[l].nIntPerWallFunctionDonor[j]);

        su2double rhoInv = 1.0/solInt[0];
        su2double vel[]  = {0.0, 0.0, 0.0};
        for(unsigned short k=0; k<nDim; ++k) vel[k] = rhoInv*solInt[k+1];

        su2double vel2Mag = vel[0]*vel[0] + vel[1]*vel[1] + vel[2]*vel[2];
        su2double eInt    = rhoInv*solInt[nVar-1] - 0.5*vel2Mag;

        fluidModel->SetTDStateRhoe(solInt[0], eInt);
        const su2double pressure = fluidModel->GetPressure();
        const su2double temperature = fluidModel->GetTemperature();
        const su2double laminarViscosity= fluidModel->GetLaminarViscosity();

        /* Subtract the prescribed wall velocity, i.e. grid velocity
           from the velocity in the exchange point. */
        for(unsigned short k=0; k<nDim; ++k) vel[k] -= gridVel[k];

        /* Determine the tangential velocity by subtracting the normal
           velocity component. */
        su2double velNorm = 0.0;
        for(unsigned short k=0; k<nDim; ++k) velNorm += normals[k]*vel[k];
        for(unsigned short k=0; k<nDim; ++k) vel[k]  -= normals[k]*velNorm;

        /* Determine the magnitude of the tangential velocity as well
           as its direction (unit vector). */
        su2double velTan = sqrt(vel[0]*vel[0] + vel[1]*vel[1] + vel[2]*vel[2]);
        velTan = max(velTan,1.e-25);

        su2double dirTan[] = {0.0, 0.0, 0.0};
        for(unsigned short k=0; k<nDim; ++k) dirTan[k] = vel[k]/velTan;

        /* Compute the wall shear stress and heat flux vector using
           the wall model. */
        su2double tauWall, qWall, viscosityWall, kOverCvWall;

        wallModel->WallShearStressAndHeatFlux(temperature, velTan, laminarViscosity, pressure,
                                              wallHeatFlux, heatFluxPrescribed,
                                              wallTemperature, temperaturePrescribed,
                                              fluidModel, tauWall, qWall, viscosityWall,
                                              kOverCvWall);

        /* Compute the wall velocity in tangential direction. */
        const su2double *solWallInt = solIntL + nPad*ii + llNVar;
        su2double velWallTan = 0.0;
        for(unsigned short k=0; k<nDim; ++k)
          velWallTan += solWallInt[k+1]*dirTan[k];
        velWallTan /= solWallInt[0];

        /* Determine the position where the viscous fluxes, viscosity and
           thermal conductivity must be stored. */
        su2double *normalFlux = viscFluxes + nPad*ii + llNVar;

        const unsigned short ind = l*nInt + ii;
        viscosityInt[ind] = viscosityWall;
        kOverCvInt[ind]   = kOverCvWall;

        /* Compute the viscous normal flux. Note that the unscaled normals
           must be used, hence the multiplication with normals[nDim]. */
        normalFlux[0] = 0.0;
        for(unsigned short k=0; k<nDim; ++k)
          normalFlux[k+1] = -normals[nDim]*tauWall*dirTan[k];
        normalFlux[nVar-1] = normals[nDim]*(qWall - tauWall*velWallTan);
      }
    }
  }
}

void CFEMDGNSSolver::ResidualViscousBoundaryFace(
                                      CConfig                  *config,
                                      CNumerics                *convNumerics,
                                      const unsigned short     nFaceSimul,
                                      const unsigned short     nPad,
                                      const CSurfaceElementFEM *surfElem,
                                      const su2double          *solInt0,
                                      const su2double          *solInt1,
                                      su2double                *paramFluxes,
                                      su2double                *fluxes,
                                      su2double                *viscFluxes,
                                      const su2double          *viscosityInt,
                                      const su2double          *kOverCvInt,
                                      su2double                *resFaces,
                                      unsigned long            &indResFaces) {
  SU2_ZONE_SCOPED

  /*--- Get the required information from the standard element, which is the
        same for all faces considered. ---*/
  const unsigned short ind          = surfElem[0].indStandardElement;
  const unsigned short nInt         = standardBoundaryFacesSol[ind].GetNIntegration();
  const unsigned short nDOFs        = standardBoundaryFacesSol[ind].GetNDOFsFace();
  const unsigned short nDOFsElem    = standardBoundaryFacesSol[ind].GetNDOFsElem();
  const su2double      constPenFace = standardBoundaryFacesSol[ind].GetPenaltyConstant();
  const su2double     *weights      = standardBoundaryFacesSol[ind].GetWeightsIntegration();

  /*------------------------------------------------------------------------*/
  /*--- Step 1: Compute the sum of the inviscid, viscous and penalty     ---*/
  /*---         fluxes in the integration points of the faces.           ---*/
  /*------------------------------------------------------------------------*/

  /* Store the normals and grid velocities of the faces in an array of
     pointers to be used in the call to ComputeInviscidFluxesFace. */
  const su2double* arrNorm[SIZE_ARR_NORM];
  const su2double* arrGridVel[SIZE_ARR_NORM];

  if(nFaceSimul > SIZE_ARR_NORM)
    SU2_MPI::Error("SIZE_ARR_NORM is too small. Increase it or decrease ALIGNED_BYTES_MATMUL",
                   CURRENT_FUNCTION);

  for(unsigned short l=0; l<nFaceSimul; ++l) {
    arrNorm[l]    = surfElem[l].metricNormalsFace.data();
    arrGridVel[l] = surfElem[l].gridVelocities.data();
  }

  /* General function to compute the inviscid fluxes, using an approximate
     Riemann solver in the integration points. */
  ComputeInviscidFluxesFace(config, nFaceSimul, nPad, nInt, arrNorm, arrGridVel,
                            solInt0, solInt1, fluxes, convNumerics);

  /* Subtract the viscous fluxes from the inviscid fluxes. */
  for(unsigned short j=0; j<(nPad*nInt); ++j) fluxes[j] -= viscFluxes[j];

  /*--- Loop over the faces in this chunk to compute the penalty fluxes. ---*/
  for(unsigned short l=0; l<nFaceSimul; ++l) {

    /* Get the length scale for the adjacent element. */
    const su2double lenScale = volElem[surfElem[l].volElemID].lenScale;

    /* Call the function PenaltyTermsFluxFace to compute the actual penalty
       terms. Use the array viscFluxes as storage. */
    PenaltyTermsFluxFace(l, nInt, nPad, solInt0, solInt1, viscosityInt,
                         viscosityInt, kOverCvInt, kOverCvInt, constPenFace,
                         lenScale, lenScale, surfElem[l].metricNormalsFace.data(),
                         viscFluxes);
  }

  /* Add the penalty fluxes to the earlier computed fluxes. */
  for(unsigned short j=0; j<(nPad*nInt); ++j) fluxes[j] += viscFluxes[j];

  /* Multiply the fluxes with the integration weight of the corresponding
     integration point. */
  for(unsigned short i=0; i<nInt; ++i) {
    su2double *flux = fluxes + i*nPad;

    for(unsigned short j=0; j<nPad; ++j)
      flux[j] *= weights[i];
  }

  /*------------------------------------------------------------------------*/
  /*--- Step 2: Compute the contribution to the residuals from the       ---*/
  /*---         integration over the surface element of the invisid      ---*/
  /*---         fluxes, viscous fluxes and penalty terms.                ---*/
  /*------------------------------------------------------------------------*/

  /* Set the value of the offset of the residual between each of the
     faces. This depends whether or not symmetrizing terms are stored.
     Also set the location where the symmetrizing terms of the first face
     must be stored. */
  unsigned long offsetRes = nDOFs;
  if( symmetrizingTermsPresent ) offsetRes += nDOFsElem;

  unsigned long indResSym = indResFaces + nDOFs;

  /* Get the correct form of the basis functions needed for the matrix
     multiplication to compute the residual. */
  const su2double *basisFaceTrans = standardBoundaryFacesSol[ind].GetBasisFaceIntegrationTranspose();

  /* Call the general function to carry out the matrix product. Use viscFluxes
     as temporary storage for the result. */
  blasFunctions->Gemm(nDOFs, nPad, nInt, basisFaceTrans, fluxes, viscFluxes, config);

  /* Loop over the number of faces in this chunk to store the residual in
     the correct locations in resFaces. */
  for(unsigned short l=0; l<nFaceSimul; ++l) {
    const unsigned short llNVar = l*nVar;

    /* Easier storage of the position in the residual array for this face
       and update the corresponding counter. */
    su2double *resFace = resFaces + indResFaces*nVar;
    indResFaces       += offsetRes;

    /* Loop over the DOFs and copy the data. */
    for(unsigned short i=0; i<nDOFs; ++i)
      for(unsigned short mm=0; mm<nVar; ++mm)
        resFace[nVar*i+mm] = viscFluxes[nPad*i+llNVar+mm];
  }

  /*------------------------------------------------------------------------*/
  /*--- Step 3: Compute and distribute the symmetrizing terms, if        ---*/
  /*---         present. Note that these terms must be distributed to    ---*/
  /*---         DOFs of the adjacent element, not only of the face.      ---*/
  /*------------------------------------------------------------------------*/

  if( symmetrizingTermsPresent ) {

    /* The symmetrizing fluxes will be multiplied by 0.5 times the theta
       parameter. Store this factor a bit easier. */
    const su2double halfTheta = 0.5*config->GetThetaInteriorPenaltyDGFEM();

    /* Loop over the simultaneously treated faces. */
    for(unsigned short l=0; l<nFaceSimul; ++l) {

      /* Compute the symmetrizing fluxes in the nDim directions. */
      SymmetrizingFluxesFace(l, nInt, nPad, solInt0, solInt1, viscosityInt,
                             viscosityInt, kOverCvInt, kOverCvInt,
                             surfElem[l].metricNormalsFace.data(), fluxes);

      /* Transform the fluxes, such that they must be multiplied with the
         gradients w.r.t. the parametric coordinates rather than the
         Cartesian coordinates of the basis functions. Also a multiplication
         with the integration weight and the theta parameter is carried out. */
      TransformSymmetrizingFluxes(l, nInt, nPad, halfTheta, fluxes, weights,
                                  surfElem[l].metricCoorDerivFace.data(),
                                  paramFluxes);
    }

    /* Call the general function to carry out the matrix product to compute
       the residual. Use fluxes as temporary storage for the result. */
    const su2double *derBasisElemTrans = standardBoundaryFacesSol[ind].GetMatDerBasisElemIntegrationTranspose();

    blasFunctions->Gemm(nDOFsElem, nPad, nInt*nDim, derBasisElemTrans, paramFluxes, fluxes, config);

    /* Loop over the faces of this chunk to store the residual in
       the correct locations in resFaces. */
    for(unsigned short l=0; l<nFaceSimul; ++l) {
      const unsigned short llNVar = l*nVar;

      /* Easier storage of the position in the residual array for this face
         and update the corresponding counter. */
      su2double *resElem = resFaces + indResSym*nVar;
      indResSym         += offsetRes;

      /* Loop over the DOFs of the element and copy the data. */
      for(unsigned short i=0; i<nDOFsElem; ++i)
        for(unsigned short mm=0; mm<nVar; ++mm)
          resElem[nVar*i+mm] = fluxes[nPad*i+llNVar+mm];
    }
  }
}
