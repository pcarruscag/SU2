/*!
 * \file CConfig.hpp
 * \brief All the information about the definition of the physical problem.
 *        The subroutines and functions are in the <i>CConfig.cpp</i> file.
 * \author F. Palacios, T. Economon, B. Tracey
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

#include "parallelization/mpi_structure.hpp"

#include <iostream>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <cstring>
#include <vector>
#include <array>
#include <stdlib.h>
#include <cmath>
#include <map>
#include <assert.h>

#include "option_structure.hpp"
#include "containers/container_decorators.hpp"
#include "toolboxes/printing_toolbox.hpp"
#include "tracy_structure.hpp"

#ifdef HAVE_CGNS
#include "cgnslib.h"
#endif

using namespace std;

/*!
 * \class CConfig
 * \brief Main class for defining the problem; basically this class reads the configuration file, and
 *        stores all the information.
 * \author F. Palacios
 */

class CConfig {
 private:
  SU2_MPI::Comm su2Communicator; /*!< \brief MPI communicator of SU2.*/
  int rank, size;                /*!< \brief MPI rank and size.*/
  bool baseConfig;
  Su2Component kindSU2;                         /*!< \brief Kind of SU2 software component.*/
  unsigned short refNonDim;                     /*!< \brief Kind of non dimensionalization.*/
  unsigned short refIncNonDim;                  /*!< \brief Kind of non dimensionalization.*/
  unsigned short kindAverageProcess;            /*!< \brief Kind of mixing process.*/
  unsigned short kindPerformanceAverageProcess; /*!< \brief Kind of mixing process.*/
  unsigned short kindMixingPlaneInterface;      /*!< \brief Kind of mixing process.*/
  unsigned short kindSpanWise;                  /*!< \brief Kind of span-wise section computation.*/
  unsigned short iZone, nZone;                  /*!< \brief Number of zones in the mesh. */
  unsigned short nZoneSpecified;                /*!< \brief Number of zones that are specified in config file. */
  su2double highliteArea;                       /*!< \brief Highlite area. */
  su2double fanPolyEff;                         /*!< \brief Fan polytropic effeciency. */
  su2double minLogResidual;                     /*!< \brief Minimum value of the log residual. */
  su2double eaScaleFactor;                      /*!< \brief Equivalent Area scaling factor */
  su2double adjointLimit;                       /*!< \brief Adjoint variable limit */
  string* convField;                            /*!< \brief Field used for convergence check.*/
  string fluidName;                             /*!< \brief name of the applied fluid. */
  CanteraOptions canteraParsedOptions;          /*!< \brief Options of the Cantera detailed chemistry model. */

  string* wndConvField; /*!< \brief Function where to apply the windowed convergence criteria for the time average of
                           the unsteady (single zone) flow problem. */
  unsigned short nConvField;     /*!< \brief Number of fields used to monitor convergence.*/
  unsigned short nWndConvField;  /*!< \brief Number of fields used to monitor time convergence.*/
  unsigned short wndCauchyElems; /*!< \brief Number of elements to evaluate in the time iteration  for convergence of
                                    the time average of the unsteady (single zone)´ flow problem.  */
  su2double wndCauchyEps; /*!< \brief Epsilon used for the convergence of the time average of the unsteady (single
                             zone)´ flow problem. */
  unsigned long wndStartConvIter; /*!< \brief Start convergence criteria at this iteration after Start_Iter_Wnd. */
  bool wndCauchyCrit; /*!< \brief True => Cauchy criterion is used for time average objective function in unsteady
                         flows. */

  bool mgAdjointFlow;                                              /*!< \brief MG with the adjoint flow problem */
  su2double *pressureLimits, *densityLimits, temperatureLimits[2]; /*!< \brief Limits for the primitive variables */
  bool actDiskDoubleSurface;                                       /*!< \brief actuator disk double surface  */
  bool engineHalfModel;       /*!< \brief only half model is in the computational grid  */
  bool actDiskSU2DEF;         /*!< \brief actuator disk double surface  */
  unsigned short nFFDIter;    /*!< \brief Iteration for the point inversion problem. */
  unsigned short ffdBlending; /*!< \brief Kind of FFD Blending function. */
  su2double ffdTol;           /*!< \brief Tolerance in the point inversion problem. */
  bool ffdIntPrev;            /*!< \brief Enables self-intersection prevention procedure within the FFD box. */
  unsigned short
      ffdIntPrevMaxIter; /*!< \brief Amount of iterations for FFD box self-intersection prevention procedure. */
  unsigned short ffdIntPrevMaxDepth;     /*!< \brief Maximum recursion depth for FFD box self-intersection procedure. */
  bool convexityCheck;                   /*!< \brief Enables convexity check on all mesh elements. */
  unsigned short convexityCheckMaxIter;  /*!< \brief Amount of iterations for convexity check in deformations. */
  unsigned short convexityCheckMaxDepth; /*!< \brief Maximum recursion depth for convexity check in deformations.*/
  su2double optRelaxFactor;              /*!< \brief Scale factor for the line search. */
  su2double optLineSearchBound;          /*!< \brief Bounds for the line search. */
  su2double startTime;
  bool continuousAdjoint, /*!< \brief Flag to know if the code is solving an adjoint problem. */
      viscous,            /*!< \brief Flag to know if the code is solving a viscous problem. */
      equivArea,          /*!< \brief Flag to know if the code is going to compute and plot the equivalent area. */
      engine,             /*!< \brief Flag to know if the code is going to compute a problem with engine. */
      invDesignCp,        /*!< \brief Flag to know if the code is going to compute and plot the inverse design. */
      invDesignHeatFlux,  /*!< \brief Flag to know if the code is going to compute and plot the inverse design. */
      windGust,           /*!< \brief Flag to know if there is a wind gust. */
      turbFixedValues, /*!< \brief Flag to know if there are fixed values for turbulence quantities in one half-plane.
                        */
      aeroelasticSimulation,  /*!< \brief Flag to know if there is an aeroelastic simulation. */
      weaklyCoupledHeat,      /*!< \brief Flag to know if a heat equation should be weakly coupled to the incompressible
                                 solver. */
      rotatingFrame,          /*!< \brief Flag to know if there is a rotating frame. */
      poissonSolver,          /*!< \brief Flag to know if we are solving  poisson forces  in plasma solver. */
      lowMachPrecon,          /*!< \brief Flag to know if we are using a low Mach number preconditioner. */
      lowMachCorr,            /*!< \brief Flag to know if we are using a low Mach number correction. */
      gravityForce,           /*!< \brief Flag to know if the gravity force is incuded in the formulation. */
      vorticityConfinement,   /*!< \brief Flag to know if the Vorticity Confinement is included in the formulation. */
      subsonicEngine,         /*!< \brief Engine intake subsonic region. */
      frozenViscCont,         /*!< \brief Flag for cont. adjoint problem with/without frozen viscosity. */
      frozenViscDisc,         /*!< \brief Flag for disc. adjoint problem with/without frozen viscosity. */
      frozenLimiterDisc,      /*!< \brief Flag for disc. adjoint problem with/without frozen limiter. */
      inconsistentDisc,       /*!< \brief Use an inconsistent (primal/dual) discrete adjoint formulation. */
      sensRemoveSharp,        /*!< \brief Flag for removing or not the sharp edges from the sensitivity computation. */
      holdGridFixed,          /*!< \brief Flag hold fixed some part of the mesh during the deformation. */
      axisymmetric,           /*!< \brief Flag for axisymmetric calculations */
      enableCuda,             /*!< \brief Flag for switching GPU computing*/
      integratedHeatFlux,     /*!< \brief Flag for heat flux BC whether it deals with integrated values.*/
      pressureBased;          /*!< \brief Flag to check if we are using a pressure-based system.*/
  su2double buffetK;          /*!< \brief Sharpness coefficient for buffet sensor.*/
  su2double buffetLambda;     /*!< \brief Offset parameter for buffet sensor.*/
  su2double dampEngineInflow; /*!< \brief Damping factor for the engine inlet. */
  su2double dampEngineExhaust;    /*!< \brief Damping factor for the engine exhaust. */
  unsigned long bcEvalFreq;       /*!< \brief Evaluation frequency for Engine and Actuator disk markers. */
  su2double dampResRestric,       /*!< \brief Damping factor for the residual restriction. */
      dampCorrecProlong;          /*!< \brief Damping factor for the correction prolongation. */
  su2double positionPlane;        /*!< \brief Position of the Near-Field (y coordinate 2D, and z coordinate 3D). */
  su2double weightCd;             /*!< \brief Weight of the drag coefficient. */
  su2double dCDDCL;               /*!< \brief Fixed Cl mode derivate . */
  su2double dCMxDCL;              /*!< \brief Fixed Cl mode derivate. */
  su2double dCMyDCL;              /*!< \brief Fixed Cl mode derivate. */
  su2double dCMzDCL;              /*!< \brief Fixed Cl mode derivate. */
  su2double clTarget;             /*!< \brief Fixed Cl mode Target Cl. */
  su2double confinementParam;     /*!< \brief Confinement paramenter for Vorticity Confinement method. */
  TimeMarching timeMarching;      /*!< \brief Steady or unsteady (time stepping or dual time stepping) computation. */
  su2double fixAzimuthalLine;     /*!< \brief Fix an azimuthal line due to misalignments of the nearfield. */
  su2double** dvValue;            /*!< \brief Previous value of the design variable. */
  su2double venkatLimiterCoeff;   /*!< \brief Limiter coefficient */
  unsigned long limiterIter;      /*!< \brief Freeze the value of the limiter after a number of iterations */
  su2double adjSharpLimiterCoeff; /*!< \brief Coefficient to identify the limit of a sharp edge. */
  unsigned short systemMeasurements; /*!< \brief System of measurements. */
  EnumRegime kindRegime;             /*!< \brief Kind of flow regime: in/compressible. */
  unsigned short* kindObjFunc;       /*!< \brief Kind of objective function. */
  su2double* weightObjFunc;          /*!< \brief Weight applied to objective function. */
  unsigned short kindSensSmooth;     /*!< \brief Kind of sensitivity smoothing technique. */
  unsigned short continuousEqns;     /*!< \brief Which equations to treat continuously (Hybrid adjoint)*/
  unsigned short discreteEqns;       /*!< \brief Which equations to treat discretely (Hybrid adjoint). */
  unsigned short* designVariable;    /*!< \brief Kind of design variable. */
  unsigned short nTimeInstances;     /*!< \brief Number of periodic time instances for  harmonic balance. */
  su2double harmonicBalancePeriod;   /*!< \brief Period of oscillation to be used with harmonic balance computations. */
  su2double deltaUnstTime,           /*!< \brief Time step for unsteady computations. */
      deltaUnstTimeND;               /*!< \brief Time step for unsteady computations (non dimensional). */
  su2double totalUnstTime,           /*!< \brief Total time for unsteady computations. */
      totalUnstTimeND;               /*!< \brief Total time for unsteady computations (non dimensional). */
  su2double currentUnstTime,         /*!< \brief Global time of the unsteady simulation. */
      currentUnstTimeND;             /*!< \brief Global time of the unsteady simulation. */
  unsigned short nMarkerEuler,       /*!< \brief Number of Euler wall markers. */
      nMarkerFarField,               /*!< \brief Number of far-field markers. */
      nMarkerCustom,                 /*!< \brief Number of custom markers. */
      nMarkerSymWall,                /*!< \brief Number of symmetry wall markers. */
      nMarkerPerBound,               /*!< \brief Number of periodic boundary markers. */
      nMarkerMixingPlaneInterface,   /*!< \brief Number of mixing plane interface boundary markers. */
      nMarkerTurbomachinery,         /*!< \brief Number turbomachinery markers. */
      nMarkerTurboPerformance,       /*!< \brief Number of turboperformance markers. */
      nSpanWiseSectionsUser, /*!< \brief Number of spanwise sections to compute 3D BC and Performance for turbomachinery
                              */
      nMarkerShroud,         /*!< \brief Number of shroud markers to set grid velocity to 0.*/
      nMarkerNearFieldBound, /*!< \brief Number of near field boundary markers. */
      nMarkerActDiskInlet,   /*!< \brief Number of actuator disk inlet markers. */
      nMarkerActDiskOutlet,  /*!< \brief Number of actuator disk outlet markers. */
      nMarkerActDiskBemInletCG,  /*!< \brief Number of actuator disk BEM inlet markers passed to MARKER_ACTDISK_BEM_CG.
                                  */
      nMarkerActDiskBemOutletCG, /*!< \brief Number of actuator disk BEM outlet markers passed to MARKER_ACTDISK_BEM_CG.
                                  */
      nMarkerActDiskBemInletAxis,  /*!< \brief Number of actuator disk BEM inlet markers passed to
                                      MARKER_ACTDISK_BEM_AXIS. */
      nMarkerActDiskBemOutletAxis, /*!< \brief Number of actuator disk BEM outlet markers passed to
                                      MARKER_ACTDISK_BEM_AXIS. */
      nMarkerDeformMeshSymPlane,   /*!< \brief Number of markers with symmetric deformation */
      nMarkerDeformMesh,           /*!< \brief Number of deformable markers at the boundary. */
      nMarkerDeformMeshInternal,   /*!< \brief Number of internal markers allowed to freely deform. */
      nMarkerFluidLoad,            /*!< \brief Number of markers in which the flow load is computed/employed. */
      nMarkerFluidInterfaceBound,  /*!< \brief Number of fluid interface markers. */
      nMarkerCHTInterface,         /*!< \brief Number of conjugate heat transfer interface markers. */
      nMarkerContactResistance,    /*!< \brief Number of CHT interfaces with contact resistance. */
      nMarkerInlet,                /*!< \brief Number of inlet flow markers. */
      nMarkerInletSpecies,         /*!< \brief Number of inlet species markers. */
      nSpeciesPerInlet,            /*!< \brief Number of species defined per inlet markers. */
      nMarkerWallSpecies,          /*!< \brief Number of wall species markers. */
      nSpeciesPerWall,             /*!< \brief Number of species defined per wall markers. */
      nMarkerInletTurb,            /*!< \brief Number of inlet turbulent markers. */
      nTurbProperties,             /*!< \brief Number of turbulent properties per inlet markers. */
      nMarkerRiemann,              /*!< \brief Number of Riemann flow markers. */
      nMarkerGiles,                /*!< \brief Number of Giles flow markers. */
      nRelaxFactorGiles,           /*!< \brief Number of relaxation factors for Giles markers. */
      nMarkerSupersonicInlet,      /*!< \brief Number of supersonic inlet flow markers. */
      nMarkerSupersonicOutlet,     /*!< \brief Number of supersonic outlet flow markers. */
      nMarkerOutlet,               /*!< \brief Number of outlet flow markers. */
      nMarkerSmoluchowskiMaxwell,  /*!< \brief Number of smoluchowski/maxwell wall boundaries. */
      nMarkerIsothermal,           /*!< \brief Number of isothermal wall boundaries. */
      nMarkerHeatFlux,             /*!< \brief Number of constant heat flux wall boundaries. */
      nMarkerHeatTransfer,         /*!< \brief Number of heat-transfer/convection wall boundaries. */
      nMarkerEngineExhaust,        /*!< \brief Number of nacelle exhaust flow markers. */
      nMarkerEngineInflow,         /*!< \brief Number of nacelle inflow flow markers. */
      nMarkerClamped,              /*!< \brief Number of clamped markers in the FEM. */
      nMarkerDisplacement,         /*!< \brief Number of displacement surface markers. */
      nMarkerLoad,                 /*!< \brief Number of load surface markers. */
      nMarkerDamper,               /*!< \brief Number of damper surface markers. */
      nMarkerLoadDir,              /*!< \brief Number of load surface markers defined by magnitude and direction. */
      nMarkerDispDir,              /*!< \brief Number of load surface markers defined by magnitude and direction. */
      nMarkerInternal,             /*!< \brief Number of internal flow markers. */
      nMarkerAll,                  /*!< \brief Total number of markers using the grid information. */
      nMarkerMax,                  /*!< \brief Max number of number of markers using the grid information. */
      nMarkerCfgFile;              /*!< \brief Total number of markers using the config file (note that in
                                          parallel computations this number can be different from nMarker_All). */

  bool inletFromFile;         /*!< \brief True if the inlet profile is to be loaded from a file. */
  string inletFilename;       /*!< \brief Filename specifying an inlet profile. */
  su2double inletMatchingTol; /*!< \brief Tolerance used when matching a point to a point from the inlet file. */
  string actDiskFileName;     /*!< \brief Filename specifying an actuator disk. */

  string *markerEuler,               /*!< \brief Euler wall markers. */
      *markerFarField,               /*!< \brief Far field markers. */
      *markerCustom, *markerSymWall, /*!< \brief Symmetry wall markers. */
      *markerPerBound,               /*!< \brief Periodic boundary markers. */
      *markerPerDonor,               /*!< \brief Rotationally periodic boundary donor markers. */
      *markerMixingPlaneInterface,   /*!< \brief MixingPlane interface boundary markers. */
      *markerTurboBoundIn,           /*!< \brief Turbomachinery performance boundary markers. */
      *markerTurboBoundOut,          /*!< \brief Turbomachinery performance boundary donor markers. */
      *markerTurbomachinery,         /*!< \breif Turbomachinery markers */
      *markerNearFieldBound,         /*!< \brief Near Field boundaries markers. */
      *markerDeformMesh,             /*!< \brief Deformable markers at the boundary. */
      *markerDeformMeshSymPlane,     /*!< \brief Marker with symmetric deformation. */
      *markerDeformMeshInternal,     /*!< \brief Internal marker allowed to freely deform. */
      *markerFluidLoad,              /*!< \brief Markers in which the flow load is computed/employed. */
      *markerFluidInterfaceBound,    /*!< \brief Fluid interface markers. */
      *markerCHTInterface,           /*!< \brief Conjugate heat transfer interface markers. */
      *markerActDiskInlet,           /*!< \brief Actuator disk inlet markers. */
      *markerActDiskOutlet,          /*!< \brief Actuator disk outlet markers. */
      *markerActDiskBemInletCG,      /*!< \brief Actuator disk BEM inlet markers passed to MARKER_ACTDISK_BEM_CG. */
      *markerActDiskBemOutletCG,     /*!< \brief Actuator disk BEM outlet markers passed to MARKER_ACTDISK_BEM_CG. */
      *markerActDiskBemInletAxis,    /*!< \brief Actuator disk BEM inlet markers passed to MARKER_ACTDISK_BEM_AXIS. */
      *markerActDiskBemOutletAxis,   /*!< \brief Actuator disk BEM outlet markers passed to MARKER_ACTDISK_BEM_AXIS. */
      *markerInlet,                  /*!< \brief Inlet flow markers. */
      *markerInletSpecies,           /*!< \brief Inlet species markers. */
      *markerWallSpecies,            /*!< \brief Wall species markers. */
      *markerInletTurb,              /*!< \brief Inlet turbulent markers. */
      *markerRiemann,                /*!< \brief Riemann markers. */
      *markerGiles,                  /*!< \brief Giles markers. */
      *markerShroud,                 /*!< \brief Shroud markers. */
      *markerSupersonicInlet,        /*!< \brief Supersonic inlet flow markers. */
      *markerSupersonicOutlet,       /*!< \brief Supersonic outlet flow markers. */
      *markerOutlet,                 /*!< \brief Outlet flow markers. */
      *markerSmoluchowskiMaxwell,    /*!< \brief Smoluchowski/Maxwell wall markers. */
      *markerIsothermal,             /*!< \brief Isothermal wall markers. */
      *markerHeatFlux,               /*!< \brief Constant heat flux wall markers. */
      *markerHeatTransfer,           /*!< \brief Heat-transfer/convection markers. */
      *markerRoughWall,              /*!< \brief Constant heat flux wall markers. */
      *markerEngineInflow,           /*!< \brief Engine Inflow flow markers. */
      *markerEngineExhaust,          /*!< \brief Engine Exhaust flow markers. */
      *markerClamped,                /*!< \brief Clamped markers. */
      *markerDisplacement,           /*!< \brief Displacement markers. */
      *markerLoad,                   /*!< \brief Load markers. */
      *markerDamper,                 /*!< \brief Damper markers. */
      *markerLoadDir,                /*!< \brief Load markers defined in cartesian coordinates. */
      *markerDispDir,                /*!< \brief Load markers defined in cartesian coordinates. */
      *markerLoadSine,               /*!< \brief Sine-wave loaded markers defined in cartesian coordinates. */
      *markerInternal,               /*!< \brief Internal flow markers. */
      *markerAllTagBound;            /*!< \brief Global index for markers using grid information. */

  su2double* exhaustTemperatureTarget;  /*!< \brief Specified total temperatures for nacelle boundaries. */
  su2double* exhaustPressureTarget;     /*!< \brief Specified total pressures for nacelle boundaries. */
  su2double* inletTtotal;               /*!< \brief Specified total temperatures for inlet boundaries. */
  su2double *riemannVar1, *riemannVar2; /*!< \brief Specified values for Riemann boundary. */
  su2double** riemannFlowDir; /*!< \brief Specified flow direction vector (unit vector) for Riemann boundaries. */
  su2double *gilesVar1, *gilesVar2, *relaxFactorAverage,
      *relaxFactorFourier;     /*!< \brief Specified values for Giles BC. */
  su2double** gilesFlowDir;    /*!< \brief Specified flow direction vector (unit vector) for Giles BC. */
  su2double* inletPtotal;      /*!< \brief Specified total pressures for inlet boundaries. */
  su2double** inletFlowDir;    /*!< \brief Specified flow direction vector (unit vector) for inlet boundaries. */
  su2double* inletTemperature; /*!< \brief Specified temperatures for a supersonic inlet boundaries. */
  su2double* inletPressure;    /*!< \brief Specified static pressures for supersonic inlet boundaries. */
  su2double** inletVelocity;   /*!< \brief Specified flow velocity vectors for supersonic inlet boundaries. */
  su2double** inletSpeciesVal; /*!< \brief Specified species vector for inlet boundaries. */
  su2double** inletTurbVal;    /*!< \brief Specified turbulent intensity and viscosity ratio for inlet boundaries. */
  WallSpeciesType**
      kindWallSpecies; /*!< \brief Species boundary condition type for wall boundaries (FLUX or VALUE) per species. */
  su2double** wallSpeciesVal;         /*!< \brief Specified species flux or value for wall boundaries per species. */
  su2double* engineInflowTarget;      /*!< \brief Specified fan face targets for nacelle boundaries. */
  su2double* inflowMach;              /*!< \brief Specified fan face mach for nacelle boundaries. */
  su2double* inflowPressure;          /*!< \brief Specified fan face pressure for nacelle boundaries. */
  su2double* inflowMassFlow;          /*!< \brief Specified fan face massflow for nacelle boundaries. */
  su2double* inflowReverseMassFlow;   /*!< \brief Specified fan face reverse massflow for nacelle boundaries. */
  su2double* inflowTotalPressure;     /*!< \brief Specified fan face total pressure for nacelle boundaries. */
  su2double* inflowTemperature;       /*!< \brief Specified fan face temperature for nacelle boundaries. */
  su2double* inflowTotalTemperature;  /*!< \brief Specified fan face total temperature for nacelle boundaries. */
  su2double* inflowRamDrag;           /*!< \brief Specified fan face ram drag for nacelle boundaries. */
  su2double* inflowForce;             /*!< \brief Specified force for nacelle boundaries. */
  su2double* inflowPower;             /*!< \brief Specified power for nacelle boundaries. */
  su2double* exhaustPressure;         /*!< \brief Specified exhaust pressure for nacelle boundaries. */
  su2double* exhaustTemperature;      /*!< \brief Specified exhaust temperature for nacelle boundaries. */
  su2double* exhaustMassFlow;         /*!< \brief Specified exhaust mass flow for nacelle boundaries. */
  su2double* exhaustTotalPressure;    /*!< \brief Specified exhaust total pressure for nacelle boundaries. */
  su2double* exhaustTotalTemperature; /*!< \brief Specified exhaust total temperature for nacelle boundaries. */
  su2double* exhaustGrossThrust;      /*!< \brief Specified exhaust gross thrust for nacelle boundaries. */
  su2double* exhaustForce;            /*!< \brief Specified exhaust force for nacelle boundaries. */
  su2double* exhaustPower;            /*!< \brief Specified exhaust power for nacelle boundaries. */
  su2double* enginePower;             /*!< \brief Specified engine power for nacelle boundaries. */
  su2double* engineMach;              /*!< \brief Specified engine mach for nacelle boundaries. */
  su2double* engineForce;             /*!< \brief Specified engine force for nacelle boundaries. */
  su2double* engineNetThrust;         /*!< \brief Specified engine net thrust for nacelle boundaries. */
  su2double* engineGrossThrust;       /*!< \brief Specified engine gross thrust for nacelle boundaries. */
  su2double* engineArea;              /*!< \brief Specified engine area for nacelle boundaries. */
  su2double* outletPressure;          /*!< \brief Specified back pressures (static) for outlet boundaries. */
  su2double* isothermalTemperature;   /*!< \brief Specified isothermal wall temperatures (static). */
  su2double* heatTransferCoeff;       /*!< \brief Specified heat transfer coefficients. */
  su2double*
      heatTransferWallTemp;   /*!< \brief Specified temperatures at infinity alongside heat transfer coefficients. */
  su2double* heatFlux;        /*!< \brief Specified wall heat fluxes. */
  su2double* roughnessHeight; /*!< \brief Equivalent sand grain roughness for the marker according to config file. */
  su2double* displValue;      /*!< \brief Specified displacement for displacement boundaries. */
  su2double* loadValue;       /*!< \brief Specified force for load boundaries. */
  su2double* damperConstant;  /*!< \brief Specified constant for damper boundaries. */
  su2double* loadDirValue;    /*!< \brief Specified force for load boundaries defined in cartesian coordinates. */
  su2double*
      loadDirMultiplier;   /*!< \brief Specified multiplier for load boundaries defined in cartesian coordinates. */
  su2double* dispDirValue; /*!< \brief Specified force for load boundaries defined in cartesian coordinates. */
  su2double*
      dispDirMultiplier; /*!< \brief Specified multiplier for load boundaries defined in cartesian coordinates. */
  su2double** loadDir;   /*!< \brief Specified flow direction vector (unit vector) for inlet boundaries. */
  su2double** dispDir;   /*!< \brief Specified structural displacement direction (unit vector). */
  su2double* actDiskInletMassFlow;          /*!< \brief Specified inlet mass flow for actuator disk. */
  su2double* actDiskInletTemperature;       /*!< \brief Specified inlet temperature for actuator disk. */
  su2double* actDiskInletTotalTemperature;  /*!< \brief Specified inlet total temperature for actuator disk. */
  su2double* actDiskInletPressure;          /*!< \brief Specified inlet pressure for actuator disk. */
  su2double* actDiskInletTotalPressure;     /*!< \brief Specified inlet total pressure for actuator disk. */
  su2double* actDiskInletRamDrag;           /*!< \brief Specified inlet ram drag for actuator disk. */
  su2double* actDiskInletForce;             /*!< \brief Specified inlet force for actuator disk. */
  su2double* actDiskInletPower;             /*!< \brief Specified inlet power for actuator disk. */
  su2double* actDiskOutletMassFlow;         /*!< \brief Specified outlet mass flow for actuator disk. */
  su2double* actDiskOutletTemperature;      /*!< \brief Specified outlet temperature for actuator disk. */
  su2double* actDiskOutletTotalTemperature; /*!< \brief Specified outlet total temperatur for actuator disk. */
  su2double* actDiskOutletPressure;         /*!< \brief Specified outlet pressure for actuator disk. */
  su2double* actDiskOutletTotalPressure;    /*!< \brief Specified outlet total pressure for actuator disk. */
  su2double* actDiskOutletGrossThrust;      /*!< \brief Specified outlet gross thrust for actuator disk. */
  su2double* actDiskOutletForce;            /*!< \brief Specified outlet force for actuator disk. */
  su2double* actDiskOutletPower;            /*!< \brief Specified outlet power for actuator disk. */
  su2double* actDiskOutletThrustBEM;        /*!< \brief Specified outlet thrust for actuator disk. */
  su2double* actDiskOutletTorqueBEM;        /*!< \brief Specified outlet torque for actuator disk. */
  su2double **actDiskPressJump, **actDiskTempJump, **actDiskOmega; /*!< \brief Specified deltas for actuator disk.*/
  su2double** actDiskBemCG[3];                                     /*!< \brief Specified center for actuator disk BEM.*/
  su2double** actDiskBemAxis[3];                                   /*!< \brief Specified axis for actuator disk BEM.*/
  su2double bemBladeAngle;                                         /*!< \brief Propeller blade angle.*/
  string bemPropFilename;                                          /*!< \brief Propeller filename.*/
  unsigned short actDiskBemFrequency; /*!< \brief Frequency of updating actuator disk with BEM. */
  su2double* actDiskDeltaPress;       /*!< \brief Specified pressure delta for actuator disk. */
  su2double* actDiskDeltaTemp;        /*!< \brief Specified temperature delta for actuator disk. */
  su2double* actDiskTotalPressRatio;  /*!< \brief Specified tot. pres. ratio for actuator disk. */
  su2double* actDiskTotalTempRatio;   /*!< \brief Specified tot. temp. ratio for actuator disk. */
  su2double* actDiskStaticPressRatio; /*!< \brief Specified press. ratio for actuator disk. */
  su2double* actDiskStaticTempRatio;  /*!< \brief Specified temp. ratio for actuator disk. */
  su2double* actDiskPower;            /*!< \brief Specified power for actuator disk. */
  su2double* actDiskMassFlow;         /*!< \brief Specified mass flow for actuator disk. */
  su2double* actDiskMach;             /*!< \brief Specified mach for actuator disk. */
  su2double* actDiskForce;            /*!< \brief Specified force for actuator disk. */
  su2double* outletMassFlow;          /*!< \brief Mass flow for outlet boundaries. */
  su2double* outletDensity;           /*!< \brief Avg. density for outlet boundaries. */
  su2double* outletArea;              /*!< \brief Area for outlet boundaries. */
  su2double* surfaceMassFlow;         /*!< \brief Massflow at the boundaries. */
  su2double* surfaceMach;             /*!< \brief Mach number at the boundaries. */
  su2double* surfaceTemperature;      /*!< \brief Temperature at the boundaries. */
  su2double* surfacePressure;         /*!< \brief Pressure at the boundaries. */
  su2double* surfaceDensity;          /*!< \brief Density at the boundaries. */
  su2double* surfaceEnthalpy;         /*!< \brief Enthalpy at the boundaries. */
  su2double* surfaceNormalVelocity;   /*!< \brief Normal velocity at the boundaries. */
  su2double* surfaceUniformity; /*!< \brief Integral measure of the streamwise uniformity (absolute) at the boundaries
                                   (non-dim). */
  su2double* surfaceSecondaryStrength; /*!< \brief Integral measure of the strength of secondary flows (absolute) at the
                                          boundaries (non-dim). */
  su2double* surfaceSecondOverUniform; /*!< \brief Integral measure of the strength of secondary flows (relative to
                                          streamwise) at the boundaries (non-dim). */
  su2double* surfaceMomentumDistortion; /*!< \brief Integral measure of the streamwise uniformity (relative to plug
                                           flow) at the boundaries (non-dim). */
  su2double* surfaceTotalTemperature;   /*!< \brief Total temperature at the boundaries. */
  su2double* surfaceTotalPressure;      /*!< \brief Total pressure at the boundaries. */
  su2double* surfacePressureDrop;       /*!< \brief Pressure drop between boundaries. */
  su2double* surfaceSpecies0;           /*!< \brief Average Species_0 at the boundaries. */
  su2double* surfaceSpeciesVariance;    /*!< \brief Species Variance at the boundaries. */
  su2double* surfaceDC60;               /*!< \brief Specified surface DC60 for nacelle boundaries. */
  su2double* surfaceIDC;                /*!< \brief Specified IDC for nacelle boundaries. */
  su2double* surfaceIDCMach;            /*!< \brief Specified IDC mach for nacelle boundaries. */
  su2double* surfaceIDR;                /*!< \brief Specified surface IDR for nacelle boundaries. */
  su2double* actDiskNetThrust;          /*!< \brief Specified net thrust for nacelle boundaries. */
  su2double* actDiskBCThrust;           /*!< \brief Specified bc thrust for nacelle boundaries. */
  su2double* actDiskBCThrustOld;        /*!< \brief Specified old bc thrust for nacelle boundaries. */
  su2double* actDiskGrossThrust;        /*!< \brief Specified gross thrust for nacelle boundaries. */
  su2double* actDiskArea;               /*!< \brief Specified area for nacelle boundaries. */
  su2double* actDiskReverseMassFlow;    /*!< \brief Specified fan face mach for nacelle boundaries. */
  su2double** periodicRotCenter;        /*!< \brief Rotational center for each periodic boundary. */
  su2double** periodicRotAngles;        /*!< \brief Rotation angles for each periodic boundary. */
  su2double** periodicTranslation;      /*!< \brief Translation vector for each periodic boundary. */
  su2double* chtContactResistance;      /*!< \brief Contact resistance values for each solid-solid CHT interface. */
  string* markerCfgFileTagBound;        /*!< \brief Global index for markers using config file. */
  unsigned short *markerAllKindBC,      /*!< \brief Global index for boundaries using grid information. */
      *markerCfgFileKindBC;             /*!< \brief Global index for boundaries using config file. */
  short* markerAllSendRecv;             /*!< \brief Information about if the boundary is sended (+), received (-). */
  short* markerAllPerBound;             /*!< \brief Global index for periodic bc using the grid information. */

  unsigned long extIter;       /*!< \brief Current external iteration number. */
  unsigned long extIterOffSet; /*!< \brief External iteration number offset. */
  unsigned long intIter;       /*!< \brief Current internal iteration number. */
  unsigned long outerIter;     /*!< \brief Current Outer iterations for multizone problems. */
  unsigned long innerIter;     /*!< \brief Current inner iterations for multizone problems. */
  unsigned long timeIter;      /*!< \brief Current time iterations for multizone problems. */
  long unstAdjointIter;  /*!< \brief Iteration number to begin the reverse time integration in the direct solver for the
                            unsteady adjoint. */
  long iterAvgObjective; /*!< \brief Iteration the number of time steps to be averaged, counting from the back */
  su2double physicalTime; /*!< \brief Physical time at the current iteration in the solver for unsteady problems. */

  unsigned short nLevelsTimeAccurateLTS; /*!< \brief Number of time levels for time accurate local time stepping. */
  unsigned short nTimeDOFsADERDG;        /*!< \brief Number of time DOFs used in the predictor step of ADER-DG. */
  su2double* timeDOFsADERDG;             /*!< \brief The location of the ADER-DG time DOFs on the interval [-1,1]. */
  unsigned short nTimeIntegrationADERDG; /*!< \brief Number of time integration points ADER-DG. */
  su2double*
      timeIntegrationADERDG; /*!< \brief The location of the ADER-DG time integration points on the interval [-1,1]. */
  su2double* weightsIntegrationADERDG; /*!< \brief The weights of the ADER-DG time integration points on the interval
                                          [-1,1]. */
  unsigned short nRKStep;              /*!< \brief Number of steps of the explicit Runge-Kutta method. */
  su2double* rkAlphaStep;              /*!< \brief Runge-Kutta beta coefficients. */

  unsigned short nQuasiNewtonSamples; /*!< \brief Number of samples used in quasi-Newton solution methods. */
  bool useVectorization;              /*!< \brief Whether to use vectorized numerics schemes. */
  bool newtonKrylov;                  /*!< \brief Use a coupled Newton method to solve the flow equations. */
  array<unsigned short, 4> nkIntParam{{20, 3, 2, 0}};           /*!< \brief Integer parameters for NK method. */
  array<su2double, 5> nkDblParam{{-2.0, 0.1, -3.0, 1e-4, 1.0}}; /*!< \brief Floating-point parameters for NK method. */
  su2double nkRelaxation = 1.0;

  unsigned short nMGLevels;  /*!< \brief Number of multigrid levels (coarse levels). */
  unsigned short nCFL;       /*!< \brief Number of CFL, one for each multigrid level. */
  su2double cflRedCoeffTurb, /*!< \brief CFL reduction coefficient on the LevelSet problem. */
      cflRedCoeffAdjFlow,    /*!< \brief CFL reduction coefficient for the adjoint problem. */
      cflRedCoeffAdjTurb,    /*!< \brief CFL reduction coefficient for the adjoint turbulent problem. */
      cflRedCoeffSpecies,    /*!< \brief CFL reduction coefficient on the species problem. */
      cflFineGrid,           /*!< \brief CFL of the finest grid. */
      maxDeltaTime,          /*!< \brief Max delta time. */
      unstCFL;               /*!< \brief Unsteady CFL number. */

  TurboPerfKind* kindTurboPerf; /*!< \brief Kind of turbomachynery architecture.*/
  TurbomachineryType* kindTurboMachinery;
  su2vector<TurboInterfaceKind> kindTurboInterface;

  /* Gradient smoothing options */
  su2double smoothingEps1;          /*!< \brief Parameter for the identity part in gradient smoothing. */
  su2double smoothingEps2;          /*!< \brief Parameter for the Laplace part in gradient smoothing. */
  bool smoothGradient;              /*!< \brief Flag for enabling gradient smoothing. */
  bool smoothSepDim;                /*!< \brief Flag for enabling separated calculation for every dimension. */
  bool smoothOnSurface;             /*!< \brief Flag for assembling the system only on the surface. */
  bool smoothDirichletSurfaceBound; /*!< \brief Flag for using zero Dirichlet boundary in the surface case. */
  EnumSobolevModus smoothNumMode;   /*!< \brief The mode in which the Sobolev smoothing solver is applied. */

  unsigned short kindGradLinearSolver, /*!< Numerical method to smooth the gradient */
      kindGradLinearSolverPrec;        /*!< \brief Preconditioner of the linear solver. */
  su2double gradLinearSolverError;     /*!< \brief Min error of the linear solver for the gradient smoothing. */
  unsigned long gradLinearSolverIter;  /*!< \brief Max iterations of the linear solver for the gradient smoothing. */

  bool reorientElements;    /*!< \brief Flag for enabling element reorientation. */
  string customObjFunc;     /*!< \brief User-defined objective function. */
  string customOutputs;     /*!< \brief User-defined functions for outputs. */
  unsigned short nDV,       /*!< \brief Number of design variables. */
      nObj, nObjW;          /*!< \brief Number of objective functions. */
  unsigned short* nDVValue; /*!< \brief Number of values for each design variable (might be different than 1 if we allow
                               arbitrary movement). */
  unsigned short nFFDBox;   /*!< \brief Number of ffd boxes. */
  unsigned short nTurboMachineryKind; /*!< \brief Number turbomachinery types specified. */
  unsigned short nTurboInterfaces;    /*!< \brief Number of turbomachiery interfaces */
  unsigned short nParamDV;            /*!< \brief Number of parameters of the design variable. */
  string dvFilename; /*!< \brief Filename for providing surface positions from an external parameterization. */
  string dvUnorderedSensFilename; /*!< \brief Filename of volume sensitivities in an unordered ASCII format. */
  string dvSensFilename;          /*!< \brief Filename of surface sensitivities written to an unordered ASCII format. */
  unsigned short sensitivityFileFormat; /*!< \brief Format of the input volume sensitivity files (SU2_DOT). */
  su2double** paramDV;                  /*!< \brief Parameters of the design variable. */
  su2double** coordFFDBox;              /*!< \brief Coordinates of the FFD boxes. */
  unsigned short** degreeFFDBox;        /*!< \brief Degree of the FFD boxes. */
  string* ffdTag;                       /*!< \brief Parameters of the design variable. */
  string* tagFFDBox;                    /*!< \brief Tag of the FFD box. */
  unsigned short geometryMode;          /*!< \brief Geometry mode (analysis or gradient computation). */
  unsigned short finestMesh;            /*!< \brief Finest mesh for the full multigrid approach. */
  unsigned short nFFDFixIDir, nFFDFixJDir, nFFDFixKDir; /*!< \brief Number of planes fixed in the FFD. */
  short *ffdFixIDir, *ffdFixJDir, *ffdFixKDir;          /*!< \brief Exact sections. */
  su2double* locationStations;                          /*!< \brief Airfoil sections in wing slicing subroutine. */

  MgCycle kindMGCycle;                             /*!< \brief Kind of multigrid cycle. */
  EnumMultizone kindMZSolver;                      /*!< \brief Kind of multizone solver.  */
  IncDensitymodel kindDensityModel;                /*!< \brief Kind of the density model for incompressible flows. */
  ChtCoupling kindCHTCoupling;                     /*!< \brief Kind of coupling method used at CHT interfaces. */
  VISCOSITYMODEL kindViscosityModel;               /*!< \brief Kind of the Viscosity Model*/
  MIXINGVISCOSITYMODEL kindMixingViscosityModel;   /*!< \brief Kind of the mixing Viscosity Model*/
  CONDUCTIVITYMODEL kindConductivityModel;         /*!< \brief Kind of the Thermal Conductivity Model */
  ConductivitymodelTurb kindConductivityModelTurb; /*!< \brief Kind of the Turbulent Thermal Conductivity Model */
  DIFFUSIVITYMODEL kindDiffusivityModel;           /*!< \brief Kind of the mass diffusivity Model */
  FreestreamOption kindFreeStreamOption;   /*!< \brief Kind of free stream option to choose if initializing with density
                                              or temperature  */
  InitOptionInc kindInitOptionInc;         /*!< \brief Kind of initialization of the incompressible solver. */
  MainSolver kindSolver;                   /*!< \brief Kind of solver: Euler, NS, Continuous adjoint, etc.  */
  LIMITER kindSlopeLimit,                  /*!< \brief Slope limiter (for the runtime eq. system). */
      kindSlopeLimitFlow,                  /*!< \brief Slope limiter for flow equations.*/
      kindSlopeLimitTurb,                  /*!< \brief Slope limiter for the turbulence equation.*/
      kindSlopeLimitAdjTurb,               /*!< \brief Slope limiter for the adjoint turbulent equation.*/
      kindSlopeLimitAdjFlow,               /*!< \brief Slope limiter for the adjoint equation.*/
      kindSlopeLimitHeat,                  /*!< \brief Slope limiter for the adjoint equation.*/
      kindSlopeLimitSpecies;               /*!< \brief Slope limiter for the species equation.*/
  LinearSolverInner kindLinearSolverInner; /*!< \brief Inner solver used in nested Krylov schemes. */
  unsigned short kindFluidModel,           /*!< \brief Kind of the Fluid Model: Ideal, van der Waals, etc. */
      kindInitOption,             /*!< \brief Kind of Init option to choose if initializing with Reynolds number or with
                                     thermodynamic conditions   */
      kindGridMovement,           /*!< \brief Kind of the static mesh movement. */
      *kindSurfaceMovement,       /*!< \brief Kind of the static mesh movement. */
      nKindSurfaceMovement,       /*!< \brief Kind of the dynamic mesh movement. */
      kindGradientMethod,         /*!< \brief Numerical method for computation of spatial gradients. */
      kindGradientMethodRecon,    /*!< \brief Numerical method for computation of spatial gradients used for upwind
                                     reconstruction. */
      kindDeformLinearSolver,     /*!< Numerical method to deform the grid */
      kindDeformLinearSolverPrec, /*!< \brief Preconditioner of the linear solver. */
      kindPoissonLinearSolver,    /*!< \brief Numerical solver for the poisson equation. */
      kindPoissonLinearSolverPrec, /*!< \brief Preconditioner of the linear solver of the poisson equation. */
      kindLinearSolver,            /*!< \brief Numerical solver for the implicit scheme. */
      kindLinearSolverPrec,        /*!< \brief Preconditioner of the linear solver. */
      kindDiscAdjLinearSolver,     /*!< \brief Linear solver for the discrete adjoint system. */
      kindDiscAdjLinearPrec,       /*!< \brief Preconditioner of the discrete adjoint linear solver. */
      kindTimeNumScheme,           /*!< \brief Global explicit or implicit time integration. */
      kindTimeIntSchemeFlow,       /*!< \brief Time integration for the flow equations. */
      kindTimeIntSchemeFEMFlow,    /*!< \brief Time integration for the flow equations. */
      kindADERPredictor,           /*!< \brief Predictor step of the ADER-DG time integration scheme. */
      kindTimeIntSchemeAdjFlow,    /*!< \brief Time integration for the adjoint flow equations. */
      kindTimeIntSchemeTurb,       /*!< \brief Time integration for the turbulence model. */
      kindTimeIntSchemeAdjTurb,    /*!< \brief Time integration for the adjoint turbulence model. */
      kindTimeIntSchemeSpecies,    /*!< \brief Time integration for the species model. */
      kindTimeIntSchemeHeat,       /*!< \brief Time integration for the wave equations. */
      kindTimeStepHeat,            /*!< \brief Time stepping method for the (fvm) heat equation. */
      nDatadrivenFiles;

  DataDrivenFluidParsedOptions datadrivenParsedOptions; /*!< \brief Options for data-driven fluid analysis. */

  StructTimeInt kindTimeIntSchemeFEA;        /*!< \brief Time integration for the FEA equations. */
  StructSpaceIte kindSpaceIteSchemeFEA;      /*!< \brief Iterative scheme for nonlinear structural analysis. */
  unsigned short kindTimeIntSchemeRadiation, /*!< \brief Time integration for the Radiation equations. */
      kindConvNumScheme,                     /*!< \brief Global definition of the convective term. */
      kindConvNumSchemeFlow,                 /*!< \brief Centered or upwind scheme for the flow equations. */
      kindConvNumSchemeFEMFlow,              /*!< \brief Finite element scheme for the flow equations. */
      kindConvNumSchemeHeat,                 /*!< \brief Centered or upwind scheme for the flow equations. */
      kindConvNumSchemeAdjFlow,              /*!< \brief Centered or upwind scheme for the adjoint flow equations. */
      kindConvNumSchemeTurb,                 /*!< \brief Centered or upwind scheme for the turbulence model. */
      kindConvNumSchemeAdjTurb,              /*!< \brief Centered or upwind scheme for the adjoint turbulence model. */
      kindConvNumSchemeSpecies,              /*!< \brief Centered or upwind scheme for the species model. */
      kindConvNumSchemeTemplate,             /*!< \brief Centered or upwind scheme for the level set equation. */
      kindFEM,            /*!< \brief Finite element scheme for the flow equations (for the runtime eq. system). */
      kindFEMFlow,        /*!< \brief Finite element scheme for the flow equations. */
      kindMatrixColoring; /*!< \brief Type of matrix coloring for sparse Jacobian computation. */

  CENTERED
  kindCentered,             /*!< \brief Centered scheme (for the runtime eq. system). */
      kindCenteredFlow,     /*!< \brief Centered scheme for the flow equations. */
      kindCenteredAdjFlow,  /*!< \brief Centered scheme for the adjoint flow equations. */
      kindCenteredTurb,     /*!< \brief Centered scheme for the turbulence model. */
      kindCenteredAdjTurb,  /*!< \brief Centered scheme for the adjoint turbulence model. */
      kindCenteredSpecies,  /*!< \brief Centered scheme for the species model. */
      kindCenteredHeat,     /*!< \brief Centered scheme for the heat transfer model. */
      kindCenteredTemplate; /*!< \brief Centered scheme for the template model. */

  FemShockCapturingDg kindFEMShockCapturingDG; /*!< \brief Shock capturing method for the FEM DG solver. */
  BgsRelaxation
      kindBGSRelaxMethod; /*!< \brief Kind of relaxation method for Block Gauss Seidel method in FSI problems. */
  bool reconstructionGradientRequired; /*!< \brief Enable or disable a second gradient calculation for upwind
                                          reconstruction only. */
  bool leastSquaresRequired; /*!< \brief Enable or disable memory allocation for least-squares gradient methods. */
  bool energyEquation;       /*!< \brief Solve the energy equation for incompressible flows. */

  UPWIND
  kindUpwind,             /*!< \brief Upwind scheme (for the runtime eq. system). */
      kindUpwindFlow,     /*!< \brief Upwind scheme for the flow equations. */
      kindUpwindAdjFlow,  /*!< \brief Upwind scheme for the adjoint flow equations. */
      kindUpwindTurb,     /*!< \brief Upwind scheme for the turbulence model. */
      kindUpwindAdjTurb,  /*!< \brief Upwind scheme for the adjoint turbulence model. */
      kindUpwindSpecies,  /*!< \brief Upwind scheme for the species model. */
      kindUpwindHeat,     /*!< \brief Upwind scheme for the heat transfer model. */
      kindUpwindTemplate; /*!< \brief Upwind scheme for the template model. */

  PBITER kindPBIter;             /*< \brief Kind of pressure-based algorithm that is used. */
  IncompSystem kindIncompSystem; /*< \brief Kind of incompressible solver. */

  bool muscl,                    /*!< \brief MUSCL scheme (for the runtime eq. system). */
      musclFlow,                 /*!< \brief MUSCL scheme for the flow equations.*/
      musclTurb,                 /*!< \brief MUSCL scheme for the turbulence equations.*/
      musclHeat,                 /*!< \brief MUSCL scheme for the (fvm) heat equation.*/
      musclAdjFlow,              /*!< \brief MUSCL scheme for the adj flow equations.*/
      musclAdjTurb,              /*!< \brief MUSCL scheme for the adj turbulence equations.*/
      musclSpecies;              /*!< \brief MUSCL scheme for the species equations.*/
  su2double musclKappa,          /*!< \brief Blending coefficient for U-MUSCL scheme (for the runtime eq. system). */
      musclKappaFlow,            /*!< \brief Blending coefficient for U-MUSCL scheme for the flow equations.*/
      musclKappaTurb,            /*!< \brief Blending coefficient for U-MUSCL scheme for the turbulence equations.*/
      musclKappaHeat,            /*!< \brief Blending coefficient for U-MUSCL scheme for the (fvm) heat equation.*/
      musclKappaAdjFlow,         /*!< \brief Blending coefficient for U-MUSCL scheme for the adj flow equations.*/
      musclKappaSpecies;         /*!< \brief Blending coefficient for U-MUSCL scheme for the species equations.*/
  bool useAccurateJacobians;     /*!< \brief Use numerically computed Jacobians for AUSM+up(2) and SLAU(2). */
  bool useAccurateTurbJacobians; /*!< \brief Use numerically computed Jacobians for standard SA turbulence model. */
  bool eulerPersson; /*!< \brief Boolean to determine whether this is an Euler simulation with Persson shock capturing.
                      */
  bool fsiProblem = false, /*!< \brief Boolean to determine whether the simulation is FSI or not. */
      multizoneProblem;    /*!< \brief Boolean to determine whether we are solving a multizone problem. */
  // bool ContactResistance = false; /*!< \brief Apply contact resistance for conjugate heat transfer. */
  unsigned short nIDDV; /*!< \brief ID for the region of FEM when computed using direct differentiation. */

  bool adMode;                             /*!< \brief Algorithmic Differentiation support. */
  bool adPreaccumulation;                  /*!< \brief Enable or disable preaccumulation in the AD mode. */
  CheckTapeType adCheckTapeType;           /*!< \brief Type of tape that is checked in a tape debug run. */
  CheckTapeVariables adCheckTapeVariables; /*!< \brief Type of variables that are checked in a tape debug run. */
  StructCompress kindMaterialCompress;     /*!< \brief Determines if the material is compressible or incompressible
                                              (structural analysis). */
  StructModel kindMaterial;           /*!< \brief Determines the material model to be used (structural analysis). */
  StructDeformation kindStructSolver; /*!< \brief Determines the geometric condition (small or large deformations) for
                                         structural analysis. */
  unsigned short kindDVFEA;           /*!< \brief Kind of Design Variable for FEA problems.*/

  unsigned short nTurbVar;       /*!< \brief Number of Turbulence variables, i.e. 1 for SA-types, 2 for SST. */
  TurbModel kindTurbModel;       /*!< \brief Turbulent model definition. */
  SpeciesModel kindSpeciesModel; /*!< \brief Species model definition. */
  TurbSgsModel kindSGSModel;     /*!< \brief LES SGS model definition. */
  TurbTransModel kindTransModel; /*!< \brief Transition model definition. */
  TurbTransCorrelation kindTransCorrelation; /*!< \brief Transition correlation model definition. */
  su2double hRoughness;                      /*!< \brief RMS roughness for Transition model. */
  unsigned short kindActDisk, kindEngineInflow, *kindDataRiemann,
      *kindDataGiles; /*!< \brief Kind of inlet boundary treatment. */
  InletType kindInlet;
  InletType* kindIncInlet;
  IncOutletType* kindIncOutlet;
  unsigned short nWallTypes;  /*!< \brief Number of wall treatment types listed. */
  unsigned short nIncInlet;   /*!< \brief Number of inlet boundary treatment types listed. */
  unsigned short nIncOutlet;  /*!< \brief Number of inlet boundary treatment types listed. */
  su2double incInletDamping;  /*!< \brief Damping factor applied to the iterative updates to the velocity at a pressure
                                 inlet in incompressible flow. */
  su2double incOutletDamping; /*!< \brief Damping factor applied to the iterative updates to the pressure at a mass flow
                                 outlet in incompressible flow. */
  bool inletUseNormal; /*!< \brief Flag for whether to use the local normal as the flow direction for a pressure inlet.
                        */
  su2double linearSolverError;              /*!< \brief Min error of the linear solver for the implicit formulation. */
  su2double deformLinearSolverError;        /*!< \brief Min error of the linear solver for the implicit formulation. */
  su2double poissonLinearSolverError;       /*!< \brief Min error of the linear solver for the poisson equation. */
  su2double linearSolverSmootherRelaxation; /*!< \brief Relaxation factor for iterative linear smoothers. */
  unsigned long linearSolverIter; /*!< \brief Max iterations of the linear solver for the implicit formulation. */
  unsigned long poissonLinearSolverIter; /*!< \brief Max iterations of the linear solver for the poisson solver*/
  unsigned long deformLinearSolverIter; /*!< \brief Max iterations of the linear solver for the implicit formulation. */
  unsigned long
      linearSolverRestartFrequency; /*!< \brief Restart frequency of the linear solver for the implicit formulation. */
  unsigned long linearSolverRestartDeflation; /*!< \brief Number of vectors used for deflated restarts. */
  unsigned long linearSolverPrecThreads; /*!< \brief Number of threads per rank for ILU and LU_SGS preconditioners. */

  struct CIluOptions {
    unsigned short fillIn = 0;    /*!< \brief ILU fill-in level. */
    bool levelScheduling = false; /*!< \brief Use level scheduling for OMP parallelization of ILU. */
    /*!< \brief Number of colored Gauss-Seidel sweeps used to build the GPU ILU factorization;
     * the triangular solves are level-scheduled and exact (no sweep count). */
    unsigned short gpuSweeps = 2;
  } iluOptions;
  su2double semiSpan; /*!< \brief Wing Semi span. */
  su2double mswAlpha; /*!< \brief Coefficient for blending states in the MSW scheme. */
  su2double roeKappa; /*!< \brief Relaxation of the Roe scheme. */

  struct CSIMPLEOptions {
    su2double transientTermRemovalFactor; /*!< \brief Coefficient for removing the transient term from the momentum
                                             coefficient. */
    su2double relaxationFactorPressure;   /*!< \brief Relaxation coefficient of the pressure corrections in the SIMPLE
                                             solver. */
    bool automaticRelaxationFactors;      /*!< \brief option for automatically computing relaxation factors for flow
                                             corrections in SIMPLE. */
    unsigned short nCorrectionsPISO;      /*!< \brief Number of corrections used in PISO algorithm. */
  } simpleOptions;

  su2double relaxationFactorAdjoint; /*!< \brief Relaxation coefficient for variable updates of adjoint solvers. */
  su2double relaxationFactorCHT;     /*!< \brief Relaxation coefficient for the update of conjugate heat variables. */
  su2double entropyFixCoeff;         /*!< \brief Entropy fix coefficient. */
  su2double maxUpdateSST;            /*!< \brief Cap for the Under-Relaxation Factor for SST Turbulent Variables*/
  su2double maxUpdateSA;             /*!< \brief Cap for the Under-Relaxation Factor for SA Turbulent Variables*/
  su2double maxUpdateFlow; /*!< \brief Cap for the Under-Relaxation Factor for Flow Density and Energy Variables*/
  unsigned short nLocationStations, /*!< \brief Number of section cuts to make when outputting mesh and cp . */
      nWingStations;                /*!< \brief Number of section cuts to make when calculating internal volume. */
  su2double kappa1stAdjFlow,        /*!< \brief Lax 1st order dissipation coefficient for adjoint flow equations (coarse
                                       multigrid levels). */
      kappa2ndAdjFlow,              /*!< \brief JST 2nd order dissipation coefficient for adjoint flow equations. */
      kappa4thAdjFlow,              /*!< \brief JST 4th order dissipation coefficient for adjoint flow equations. */
      kappa1stFlow, /*!< \brief Lax 1st order dissipation coefficient for flow equations (coarse multigrid levels). */
      kappa2ndFlow, /*!< \brief JST 2nd order dissipation coefficient for flow equations. */
      kappa4thFlow, /*!< \brief JST 4th order dissipation coefficient for flow equations. */
      centJacFixFactor,    /*!< \brief Multiply the dissipation contribution to the Jacobian of central schemes
                                          by this factor to make the global matrix more diagonal dominant. */
      centIncJacFixFactor; /*!< \brief Multiply the dissipation contribution to the Jacobian of incompressible central
                              schemes */
  su2double geoWaterlineLocation; /*!< \brief Location of the waterline. */

  su2double minBetaRoeTurkel,         /*!< \brief Minimum value of Beta for the Roe-Turkel low Mach preconditioner. */
      maxBetaRoeTurkel;               /*!< \brief Maximum value of Beta for the Roe-Turkel low Mach preconditioner. */
  unsigned long gridDefNonlinearIter; /*!< \brief Number of nonlinear increments for grid deformation. */
  unsigned short deformStiffnessType; /*!< \brief Type of element stiffness imposed for FEA mesh deformation. */
  bool deformMesh;                    /*!< \brief Determines whether the mesh will be deformed. */
  bool deformOutput;                  /*!< \brief Print the residuals during mesh deformation to the console. */
  su2double deformTolFactor; /*!< \brief Factor to multiply smallest volume for deform tolerance (0.001 default) */
  su2double deformCoeff;     /*!< \brief Deform coeffienct */
  su2double deformLimit;     /*!< \brief Deform limit */
  DeformKind deformKind;     /*!< \brief Type of mesh deformation */
  struct CRBFParam {
    bool dataReduction;        /*!< \brief Determines use of data reduction methods for RBF mesh deformation. */
    su2double greedyTolerance; /*!< \brief Tolerance used in the greedy data reduction for RBF mesh deformation. */
  } rbfParam;
  unsigned short ffdContinuity;  /*!< \brief Surface continuity at the intersection with the FFD */
  unsigned short ffdCoordSystem; /*!< \brief Define the coordinates system */
  su2double deformElasticityMod, /*!< \brief Young's modulus for volume deformation stiffness model */
      deformPoissonRatio,        /*!< \brief Poisson's ratio for volume deformation stiffness model */
      deformStiffLayerSize; /*!< \brief Size of the layer of highest stiffness for wall distance-based mesh stiffness */
  bool ffdSymmetryPlane;    /*!< \brief FFD symmetry plane. */

  su2double mach;                             /*!< \brief Mach number. */
  su2double reynolds;                         /*!< \brief Reynolds number. */
  su2double froude;                           /*!< \brief Froude number. */
  su2double lengthReynolds;                   /*!< \brief Reynolds length (dimensional). */
  su2double aoA,                              /*!< \brief Angle of attack (just external flow). */
      iH, aoS, aoAOffset, aoSOffset, aoASens; /*!< \brief Angle of sideSlip (just external flow). */
  bool fixedCLMode;                           /*!< \brief Activate fixed CL mode (external flow only). */
  bool evalDOFDCX;                            /*!< \brief Activate fixed CL mode (external flow only). */
  bool discardInFiles;                        /*!< \brief Discard angle of attack in solution and geometry files. */
  su2double targetCL;                         /*!< \brief Specify a target CL instead of AoA (external flow only). */
  su2double totalCM;                          /*!< \brief Specify a Total CM instead of AoA (external flow only). */
  su2double totalCD;                          /*!< \brief Specify a target CD instead of AoA (external flow only). */
  su2double dCLDAlpha;                        /*!< \brief value of dCl/dAlpha. */
  unsigned long iterFixedCM;        /*!< \brief Iterations to re-evaluate the angle of attack (external flow only). */
  unsigned long iterFixedNetThrust; /*!< \brief Iterations to re-evaluate the angle of attack (external flow only). */
  unsigned long iterDCLDAlpha;      /*!< \brief Number of iterations to evaluate dCL_dAlpha. */
  unsigned long updateAlpha;        /*!< \brief Iterations to re-evaluate the angle of attack (external flow only). */
  unsigned long updateIH;           /*!< \brief Iterations to re-evaluate the angle of attack (external flow only). */
  unsigned long updateBCThrust;     /*!< \brief Iterations to re-evaluate the angle of attack (external flow only). */
  su2double dNetThrustDBCThrust;    /*!< \brief value of dNetThrust/dBCThrust. */
  bool updateBCThrustBool; /*!< \brief Boolean flag for whether to update the AoA for fixed lift mode on a given
                              iteration. */
  bool updateAoA; /*!< \brief Boolean flag for whether to update the AoA for fixed lift mode on a given iteration. */
  unsigned long
      updateAoAIterLimit;        /*!< \brief Limit on number of iterations between AoA updates for fixed lift mode. */
  bool finiteDifferenceMode;     /*!< \brief Flag to run the finite difference mode in fixed Cl mode. */
  su2double chargeCoeff;         /*!< \brief Charge coefficient (just for poisson problems). */
  unsigned short cauchyFuncFlow, /*!< \brief Function where to apply the convergence criteria in the flow problem. */
      cauchyFuncAdjFlow,         /*!< \brief Function where to apply the convergence criteria in the adjoint problem. */
      cauchyElems;               /*!< \brief Number of elements to evaluate. */
  unsigned short residualFuncFlow;  /*!< \brief Equation to apply residual convergence to. */
  unsigned short resFEMCRIT;        /*!< \brief Criteria to apply to the FEM convergence (absolute/relative). */
  unsigned long startConvIter;      /*!< \brief Start convergence criteria at iteration. */
  su2double cauchyEps;              /*!< \brief Epsilon used for the convergence. */
  bool restart,                     /*!< \brief Restart solution (for direct, adjoint, and linearized problems).*/
      wrtRestartCompact,            /*!< \brief Write compact restart files with minimum nr. of variables. */
      readBinaryRestart,            /*!< \brief Read binary SU2 native restart files.*/
      wrtRestartOverwrite,          /*!< \brief Overwrite restart files or append iteration number.*/
      wrtSurfaceOverwrite,          /*!< \brief Overwrite surface output files or append iteration number.*/
      wrtVolumeOverwrite,           /*!< \brief Overwrite volume output files or append iteration number.*/
      pyCustomSource,               /*!< \brief Use a user-defined custom source term .*/
      restartFlow;                  /*!< \brief Restart flow solution for adjoint and linearized problems. */
  unsigned short nMarkerMonitoring, /*!< \brief Number of markers to monitor. */
      nMarkerDesigning,             /*!< \brief Number of markers for the objective function. */
      nMarkerGeoEval,               /*!< \brief Number of markers for the objective function. */
      nMarkerZoneInterface,         /*!< \brief Number of markers in the zone interface. */
      nMarkerPlotting,              /*!< \brief Number of markers to plot. */
      nMarkerAnalyze,               /*!< \brief Number of markers to analyze. */
      nMarkerCreateCopy,            /*!< \brief Number of markers to duplicate. */
      nMarkerMoving,                /*!< \brief Number of markers in motion (DEFORMING, MOVING_WALL). */
      nMarkerPyCustom,              /*!< \brief Number of markers that are customizable in Python. */
      nMarkerDV,                    /*!< \brief Number of markers affected by the design variables. */
      nMarkerWallFunctions,         /*!< \brief Number of markers for which wall functions must be applied. */
      nMarkerStrongBC,              /*!< \brief Number of markers for which a strong BC must be applied. */
      nMarkerSobolevBC;             /*!< \brief Number of markers treaded in the gradient problem. */
  string *markerMonitoring,         /*!< \brief Markers to monitor. */
      *markerDesigning,             /*!< \brief Markers to design. */
      *markerGeoEval,               /*!< \brief Markers to evaluate geometry. */
      *markerPlotting,              /*!< \brief Markers to plot. */
      *markerAnalyze,               /*!< \brief Markers to analyze. */
      *markerCreateCopy,            /*!< \brief Markers to duplicate. */
      *markerZoneInterface,         /*!< \brief Markers in the FSI interface. */
      *markerMoving,                /*!< \brief Markers in motion (DEFORMING, MOVING_WALL). */
      *markerPyCustom,              /*!< \brief Markers that are customizable in Python. */
      *markerDV,                    /*!< \brief Markers affected by the design variables. */
      *markerWallFunctions,         /*!< \brief Markers for which wall functions must be applied. */
      *markerStrongBC,              /*!< \brief Markers for which a strong BC must be applied. */
      *markerSobolevBC;             /*!< \brief Markers in the gradient solver */

  unsigned short nConfigFiles;      /*!< \brief Number of config files for multiphysics problems. */
  string* configFilenames;          /*!< \brief List of names for configuration files. */
  SstOptions* sstOptions;           /*!< \brief List of modifications/corrections/versions of SST turbulence model.*/
  SaOptions* saOptions;             /*!< \brief List of modifications/corrections/versions of SA turbulence model.*/
  LmOptions* lmOptions;             /*!< \brief List of modifications/corrections/versions of SA turbulence model.*/
  RoughsstModel kindRoughSSTModel;  /*!< \brief List of modifications/corrections/versions of rough-wall boundary
                                       conditions for SST turbulence model.*/
  unsigned short nSSTOptions;       /*!< \brief Number of SST options specified. */
  unsigned short nSAOptions;        /*!< \brief Number of SA options specified. */
  unsigned short nLMOptions;        /*!< \brief Number of SA options specified. */
  WallFunctions* kindWallFunctions; /*!< \brief The kind of wall function to use for the corresponding markers. */
  unsigned short** intInfoWallFunctions; /*!< \brief Additional integer information for the wall function markers. */
  su2double** doubleInfoWallFunctions;   /*!< \brief Additional double information for the wall function markers. */
  unsigned short *markerAllMonitoring,   /*!< \brief Global index for monitoring using the grid information. */
      *markerAllGeoEval,                 /*!< \brief Global index for geometrical evaluation. */
      *markerAllPlotting,                /*!< \brief Global index for plotting using the grid information. */
      *markerAllAnalyze,                 /*!< \brief Global index for plotting using the grid information. */
      *markerAllZoneInterface,      /*!< \brief Global index for FSI interface markers using the grid information. */
      *markerAllTurbomachinery,     /*!< \brief Global index for Turbomachinery markers using the grid information. */
      *markerAllTurbomachineryFlag, /*!< \brief Global index for Turbomachinery markers flag using the grid information.
                                     */
      *markerAllMixingPlaneInterface, /*!< \brief Global index for MixingPlane interface markers using the grid
                                         information. */
      *markerAllGiles,                /*!< \brief Global index for Giles markers using the grid information. */
      *markerAllDV,                 /*!< \brief Global index for design variable markers using the grid information. */
      *markerAllMoving,             /*!< \brief Global index for moving surfaces using the grid information. */
      *markerAllDeformMesh,         /*!< \brief Global index for deformable markers at the boundary. */
      *markerAllDeformMeshSymPlane, /*!< \brief Global index for markers with symmetric deformations. */
      *markerAllDeformMeshInternal, /*!< \brief Global index for internal markers with free deformation. */
      *markerAllFluidLoad,          /*!< \brief Global index for markers in which the flow load is computed/employed. */
      *markerAllPyCustom,       /*!< \brief Global index for Python customizable surfaces using the grid information. */
      *markerAllDesigning,      /*!< \brief Global index for moving using the grid information. */
      *markerAllSobolevBC,      /*!< \brief Global index for boundary condition applied to gradient smoothing. */
      *markerCfgFileMonitoring, /*!< \brief Global index for monitoring using the config information. */
      *markerCfgFileDesigning,  /*!< \brief Global index for monitoring using the config information. */
      *markerCfgFileGeoEval,    /*!< \brief Global index for monitoring using the config information. */
      *markerCfgFilePlotting,   /*!< \brief Global index for plotting using the config information. */
      *markerCfgFileAnalyze,    /*!< \brief Global index for plotting using the config information. */
      *markerCfgFileZoneInterface,        /*!< \brief Global index for FSI interface using the config information. */
      *markerCfgFileTurbomachinery,       /*!< \brief Global index for Turbomachinery  using the config information. */
      *markerCfgFileTurbomachineryFlag,   /*!< \brief Global index for Turbomachinery flag using the config information.
                                           */
      *markerCfgFileMixingPlaneInterface, /*!< \brief Global index for MixingPlane interface using the config
                                             information. */
      *markerCfgFileGiles,              /*!< \brief Global index for Giles markers flag using the config information. */
      *markerCfgFileMoving,             /*!< \brief Global index for moving surfaces using the config information. */
      *markerCfgFileDeformMesh,         /*!< \brief Global index for deformable markers at the boundary. */
      *markerCfgFileDeformMeshSymPlane, /*!< \brief Global index for markers with symmetric deformations. */
      *markerCfgFileDeformMeshInternal, /*!< \brief Global index for internal markers with free deformation. */
      *markerCfgFileFluidLoad, /*!< \brief Global index for markers in which the flow load is computed/employed. */
      *markerCfgFilePyCustom, /*!< \brief Global index for Python customizable surfaces using the config information. */
      *markerCfgFileDV,       /*!< \brief Global index for design variable markers using the config information. */
      *markerCfgFilePerBound, /*!< \brief Global index for periodic boundaries using the config information. */
      *markerCfgFileSobolevBC;   /*!< \brief Global index for boundary condition applied to gradient smoothing using the
                                    config information. */
  string* planeTag;              /*!< \brief Global index for the plane adaptation (upper, lower). */
  su2double* nBlades;            /*!< \brief number of blades for turbomachinery computation. */
  unsigned short geoDescription; /*!< \brief Description of the geometry. */
  unsigned short meshFileFormat; /*!< \brief Mesh input format. */
  unsigned short meshOutFileFormat;            /*!< \brief Mesh output format. */
  TabOutput tabFileFormat;                     /*!< \brief Format of the output files. */
  VolumeOutputPrecision volumeOutputPrecision; /*!< \brief Floating-point type of the volume and surface fields. */
  unsigned short outputPrecision;              /*!< \brief <ofstream>.precision(value) for SU2_DOT and HISTORY output */
  unsigned short actDiskJump;                  /*!< \brief Format of the output files. */
  unsigned long startWindowIteration;          /*!< \brief Starting Iteration for long time Windowing apporach . */
  unsigned short nCFLAdaptParam;               /*!< \brief Number of CFL parameters provided in config. */
  unsigned long outlierMitigationParam[4];     /*!< \brief Parameters of outlier mitigation strategy. */
  bool cflAdapt;                               /*!< \brief Use adaptive CFL number. */
  bool hbPrecondition;              /*!< \brief Flag to turn on harmonic balance source term preconditioning */
  su2double refArea,                /*!< \brief Reference area for coefficient computation. */
      refElemLength,                /*!< \brief Reference element length for computing the slope limiting epsilon. */
      refSharpEdges,                /*!< \brief Reference coefficient for detecting sharp edges. */
      refLength,                    /*!< \brief Reference length for moment computation. */
      *refOriginMomentX,            /*!< \brief X Origin for moment computation. */
      *refOriginMomentY,            /*!< \brief Y Origin for moment computation. */
      *refOriginMomentZ,            /*!< \brief Z Origin for moment computation. */
      *cflAdaptParam,               /*!< \brief Information about the CFL ramp. */
      *relaxFactorGiles,            /*!< \brief Information about the under relaxation factor for Giles BC. */
      *cfl,                         /*!< \brief CFL number. */
      domainVolume;                 /*!< \brief Volume of the computational grid. */
  unsigned short nRefOriginMomentX, /*!< \brief Number of X-coordinate moment computation origins. */
      nRefOriginMomentY,            /*!< \brief Number of Y-coordinate moment computation origins. */
      nRefOriginMomentZ;            /*!< \brief Number of Z-coordinate moment computation origins. */
  unsigned short nMeshBoxSize;
  short* meshBoxSize; /*!< \brief Array containing the number of grid points in the x-, y-, and z-directions for the
                         analytic RECTANGLE and BOX grid formats. */
  unsigned short
      meshBoxPSolFEM;       /*!< \brief FEM polynomial degree of the solution for the RECTANGLE and BOX grid formats. */
  string meshFileName,      /*!< \brief Mesh input file. */
      meshOutFileName,      /*!< \brief Mesh output file. */
      solutionFileName,     /*!< \brief Flow solution input file. */
      solutionAdjFileName,  /*!< \brief Adjoint solution input file for drag functional. */
      volumeFileName,       /*!< \brief Flow variables output file. */
      convFileName,         /*!< \brief Convergence history output file. */
      breakdownFileName,    /*!< \brief Breakdown output file. */
      restartFileName,      /*!< \brief Restart file for flow variables. */
      restartAdjFileName,   /*!< \brief Restart file for adjoint variables, drag functional. */
      adjFileName,          /*!< \brief Output file with the adjoint variables. */
      objFuncGradFileName,  /*!< \brief Gradient of the objective function. */
      objFuncValueFileName, /*!< \brief Objective function. */
      surfCoeffFileName,    /*!< \brief Output file with the flow variables on the surface. */
      surfAdjCoeffFileName, /*!< \brief Output file with the adjoint variables on the surface. */
      surfSensFileName,     /*!< \brief Output file for the sensitivity on the surface (discrete adjoint). */
      volSensFileName,      /*!< \brief Output file for the sensitivity in the volume (discrete adjoint). */
      objFuncHessFileName;  /*!< \brief Hessian approximation obtained by the Sobolev smoothing solver. */
  bool multizoneAdaptFileName; /*!< \brief Append zone number to solution and restart file names. */

  bool wrtPerformance,              /*!< \brief Write the performance summary at the end of a calculation.  */
      wrtADStatistics,              /*!< \brief Write the tape statistics (discrete adjoint).  */
      wrtMeshQuality,               /*!< \brief Write the mesh quality statistics to the visualization files.  */
      wrtMultiGrid,                 /*!< \brief Write the coarse grids to the visualization files.  */
      wrtProjectedSensitivity,      /*!< \brief Write projected sensitivities (dJ/dx) on surfaces to ASCII file. */
      plotSectionForces;            /*!< \brief Write sectional forces for specified markers. */
  unsigned short consoleOutputVerb, /*!< \brief Level of verbosity for console output */
      kindAverage;                  /*!< \brief Particular average for the marker analyze. */
  su2double gamma,                  /*!< \brief Ratio of specific heats of the gas. */
      bulkModulus,                  /*!< \brief Value of the bulk modulus for incompressible flows. */
      betaFactor,       /*!< \brief Value of the epsilon^2 multiplier for Beta for the incompressible preconditioner. */
      gasConstant,      /*!< \brief Specific gas constant. */
      gasConstantND,    /*!< \brief Non-dimensional specific gas constant. */
      *molecularWeight; /*!< \brief Molecular weight of an incompressible ideal gas (g/mol). */
  unsigned short nMolecularWeight,  /*!< \brief Number of species molecular weights. */
      nSpecificHeatCp;              /*!< \brief Number of species specific heat constants at constant pressure. */
  su2double *specificHeatCp,        /*!< \brief Specific heat at constant pressure. */
      thermalExpansionCoeff,        /*!< \brief Thermal expansion coefficient. */
      thermalExpansionCoeffND,      /*!< \brief Non-dimensional thermal expansion coefficient. */
      incDensityRef,                /*!< \brief Reference density for custom incompressible non-dim. */
      incVelocityRef,               /*!< \brief Reference velocity for custom incompressible non-dim. */
      incTemperatureRef,            /*!< \brief Reference temperature for custom incompressible non-dim. */
      incDensityInit,               /*!< \brief Initial density for incompressible flows. */
      incTemperatureInit,           /*!< \brief Initial temperature for incompressible flows w/ heat transfer. */
      heatFluxRef,                  /*!< \brief Reference heat flux for non-dim. */
      gasConstantRef,               /*!< \brief Reference specific gas constant. */
      temperatureCritical,          /*!< \brief Critical Temperature for real fluid model.  */
      pressureCritical,             /*!< \brief Critical Pressure for real fluid model.  */
      densityCritical,              /*!< \brief Critical Density for real fluid model.  */
      acentricFactor,               /*!< \brief Acentric Factor for real fluid model.  */
      *muConstant,                  /*!< \brief Constant viscosity for ConstantViscosity model.  */
      *thermalConductivityConstant, /*!< \brief Constant thermal conductivity for ConstantConductivity model.  */
      *muRef,                       /*!< \brief Reference viscosity for Sutherland model.  */
      *muTemperatureRef,            /*!< \brief Reference temperature for Sutherland model.  */
      *muS;                         /*!< \brief Reference S for Sutherland model.  */
  unsigned short nMuConstant,       /*!< \brief Number of species constant viscosities. */
      nMuRef,                       /*!< \brief Number of species reference constants for Sutherland model. */
      nMuTemperatureRef,            /*!< \brief Number of species reference temperature for Sutherland model. */
      nMuS,                         /*!< \brief Number of species reference S for Sutherland model. */
      nThermalConductivityConstant, /*!< \brief Number of species constant thermal conductivity. */
      nPrandtlLam,                  /*!< \brief Number of species laminar Prandtl number. */
      nPrandtlTurb,                 /*!< \brief Number of species turbulent Prandtl number. */
      nConstantLewisNumber;         /*!< \brief Number of species Lewis Number. */
  su2double diffusivityConstant;    /*!< \brief Constant mass diffusivity for scalar transport.  */
  su2double diffusivityConstantND;  /*!< \brief Non-dim. constant mass diffusivity for scalar transport.  */
  su2double schmidtNumberLaminar;   /*!< \brief Laminar Schmidt number for mass diffusion.  */
  su2double schmidtNumberTurbulent; /*!< \brief Turbulent Schmidt number for mass diffusion.  */
  su2double* constantLewisNumber;   /*!< \brief Different Lewis number for mass diffusion.  */
  array<su2double, N_POLY_COEFFS> cpPolyCoefficientsND{
      {0.0}}; /*!< \brief Definition of the non-dimensional temperature polynomial coefficients for specific heat Cp. */
  array<su2double, N_POLY_COEFFS> muPolyCoefficientsND{
      {0.0}}; /*!< \brief Definition of the non-dimensional temperature polynomial coefficients for viscosity. */
  array<su2double, N_POLY_COEFFS> ktPolyCoefficientsND{{0.0}}; /*!< \brief Definition of the non-dimensional temperature
                                                                  polynomial coefficients for thermal conductivity. */
  su2double turbIntensityAndViscRatioFreeStream[2]; /*!< \brief Freestream turbulent intensity and viscosity ratio for
                                                       turbulence and transition models. */
  su2double energyFreeStream,                       /*!< \brief Free-stream total energy of the fluid.  */
      modVelFreeStream,                             /*!< \brief Magnitude of the free-stream velocity of the fluid.  */
      modVelFreeStreamND,            /*!< \brief Non-dimensional magnitude of the free-stream velocity of the fluid.  */
      densityFreeStream,             /*!< \brief Free-stream density of the fluid. */
      viscosityFreeStream,           /*!< \brief Free-stream viscosity of the fluid.  */
      thermalConductivityFreeStream, /*!< \brief Free-stream thermal conductivity of the fluid. */
      specificHeatCpFreeStream, /*!< \brief Free-stream specific heat capacity at constant pressure of the fluid.  */
      tkeFreeStream,            /*!< \brief Total turbulent kinetic energy of the fluid.  */
      intermittencyFreeStream,  /*!< \brief Freestream intermittency (for sagt transition model) of the fluid.  */
      reThetaTFreeStream, /*!< \brief Freestream Transition Momentum Thickness Reynolds Number (for LM transition model)
                             of the fluid.  */
      nuFactorFreeStream, /*!< \brief Ratio of turbulent to laminar viscosity. */
      nuFactorEngine,     /*!< \brief Ratio of turbulent to laminar viscosity at the engine. */
      kFactorLowerLimit,  /*!< \Non dimensional coefficient for lower limit of K in SST model. */
      omegaFactorLowerLimit,       /*!< \Non dimensional coefficient for lower limit of omega in SST model. */
      secondaryFlowActDisk,        /*!< \brief Ratio of turbulent to laminar viscosity at the actuator disk. */
      initialBCThrust,             /*!< \brief Ratio of turbulent to laminar viscosity at the actuator disk. */
      pressureFreeStream,          /*!< \brief Total pressure of the fluid. */
      pressureThermodynamic,       /*!< \brief Thermodynamic pressure of the fluid. */
      temperatureFreeStream,       /*!< \brief Total temperature of the fluid.  */
      temperatureVeFreeStream;     /*!< \brief Total vibrational-electronic temperature of the fluid.  */
  bool out2inMdotEngine;           /*!< \brief Flag to use engine outlet mass flow as engine inlet mass flow. */
  unsigned short wallModelMaxIter; /*!< \brief maximum number of iterations for the Newton method for the wall model */
  su2double wallModelKappa,        /*!< \brief von Karman constant kappa for turbulence wall modeling */
      wallModelB,                  /*!< \brief constant B for turbulence wall modeling */
      wallModelRelFac,             /*!< \brief relaxation factor for the Newton method used in the wall model */
      wallModelMinYplus;           /*!< \brief minimum Y+ value, below which the wall model is not used anymore */
  su2double *prandtlLam,           /*!< \brief Laminar Prandtl number for the gas.  */
      *prandtlTurb,                /*!< \brief Turbulent Prandtl number for the gas.  */
      lengthRef,                   /*!< \brief Reference length for non-dimensionalization. */
      pressureRef,                 /*!< \brief Reference pressure for non-dimensionalization.  */
      temperatureRef,              /*!< \brief Reference temperature for non-dimensionalization.*/
      temperatureVeRef,          /*!< \brief Reference vibrational-electronic temperature for non-dimensionalization.*/
      densityRef,                /*!< \brief Reference density for non-dimensionalization.*/
      velocityRef,               /*!< \brief Reference velocity for non-dimensionalization.*/
      timeRef,                   /*!< \brief Reference time for non-dimensionalization. */
      viscosityRef,              /*!< \brief Reference viscosity for non-dimensionalization. */
      thermalConductivityRef,    /*!< \brief Reference conductivity for non-dimensionalization. */
      energyRef,                 /*!< \brief Reference viscosity for non-dimensionalization. */
      wallTemperature,           /*!< \brief Temperature at an isotropic wall in Kelvin. */
      omegaRef,                  /*!< \brief Reference angular velocity for non-dimensionalization. */
      forceRef,                  /*!< \brief Reference body force for non-dimensionalization. */
      pressureFreeStreamND,      /*!< \brief Farfield pressure value (external flow). */
      pressureThermodynamicND,   /*!< \brief Farfield thermodynamic pressure value. */
      temperatureFreeStreamND,   /*!< \brief Farfield temperature value (external flow). */
      temperatureVeFreeStreamND, /*!< \brief Farfield vibrational-electronic temperature value (external flow). */
      densityFreeStreamND,       /*!< \brief Farfield density value (external flow). */
      velocityFreeStreamND[3],   /*!< \brief Farfield velocity values (external flow). */
      energyFreeStreamND,        /*!< \brief Farfield energy value (external flow). */
      viscosityFreeStreamND,     /*!< \brief Farfield viscosity value (external flow). */
      thermalConductivityFreeStreamND, /*!< \brief Farfield thermal conductivity value (external flow). */
      specificHeatCpFreeStreamND,      /*!< \brief Farfield specific heat capacity at constant pressure value (external
                                          flow). */
      tkeFreeStreamND,                 /*!< \brief Farfield kinetic energy (external flow). */
      omegaFreeStreamND,               /*!< \brief Specific dissipation (external flow). */
      omegaFreeStream;                 /*!< \brief Specific dissipation (external flow). */
  bool variableDensity;                /*!< \brief Variable density for incompressible flow. */
  unsigned short nElectricConstant;    /*!< \brief Number of different electric constants. */
  su2double* electricConstant;         /*!< \brief Dielectric constant modulus. */
  su2double knowlesB,                  /*!< \brief Knowles material model constant B. */
      knowlesN;                        /*!< \brief Knowles material model constant N. */
  bool deEffects;                      /*!< Application of DE effects to FE analysis */
  bool refGeom, refGeomSurf;           /*!< Read a reference geometry for optimization purposes. */
  unsigned long refNodeID;             /*!< \brief Global ID for the reference node (optimization). */
  string refGeomFEMFileName;           /*!< \brief File name for reference geometry. */
  unsigned short refGeomFileFormat;    /*!< \brief Mesh input format. */
  Struct2dform kind2DElasForm;         /*!< \brief Kind of bidimensional elasticity solver. */
  unsigned short nIterFSIRamp;         /*!< \brief Number of FSI subiterations during which a ramp is applied. */
  unsigned short iInst;                /*!< \brief Current instance value */
  su2double aitkenStatRelax;           /*!< \brief Aitken's relaxation factor (if set as static) */
  su2double aitkenDynMaxInit;          /*!< \brief Aitken's maximum dynamic relaxation factor for the first iteration */
  su2double aitkenDynMinInit;          /*!< \brief Aitken's minimum dynamic relaxation factor for the first iteration */
  bool rampAndRelease;                 /*!< \brief option for ramp load and release */
  bool sineLoad;                       /*!< \brief option for sine load */
  su2double thermalDiffusivity;        /*!< \brief Thermal diffusivity used in the heat solver. */
  su2double machMotion;                /*!< \brief Mach number based on mesh velocity and freestream quantities. */

  su2double motionOrigin[3] = {0.0}, /*!< \brief Mesh motion origin. */
      translationRate[3] = {0.0},    /*!< \brief Translational velocity of the mesh. */
      rotationRate[3] = {0.0},       /*!< \brief Angular velocity of the mesh . */
      pitchingOmega[3] = {0.0},      /*!< \brief Angular frequency of the mesh pitching. */
      pitchingAmpl[3] = {0.0},       /*!< \brief Pitching amplitude. */
      pitchingPhase[3] = {0.0},      /*!< \brief Pitching phase offset. */
      plungingOmega[3] = {0.0},      /*!< \brief Angular frequency of the mesh plunging. */
      plungingAmpl[3] = {0.0};       /*!< \brief Plunging amplitude. */
  su2double *markerMotionOrigin,     /*!< \brief Mesh motion origin of marker. */
      *markerTranslationRate,        /*!< \brief Translational velocity of marker. */
      *markerRotationRate,           /*!< \brief Angular velocity of marker. */
      *markerPitchingOmega,          /*!< \brief Angular frequency of marker. */
      *markerPitchingAmpl,           /*!< \brief Pitching amplitude of marker. */
      *markerPitchingPhase,          /*!< \brief Pitching phase offset of marker. */
      *markerPlungingOmega,          /*!< \brief Angular frequency of marker.. */
      *markerPlungingAmpl;           /*!< \brief Plunging amplitude of marker. */

  unsigned short nMarkerMotionOrigin, /*!< \brief Number of values provided for mesh motion origin of marker. */
      nMarkerTranslation,             /*!< \brief Number of values provided for translational velocity of marker. */
      nMarkerRotationRate,            /*!< \brief Number of values provided for angular velocity of marker. */
      nMarkerPitchingOmega,           /*!< \brief Number of values provided for angular frequency of marker. */
      nMarkerPitchingAmpl,            /*!< \brief Number of values provided for pitching amplitude of marker. */
      nMarkerPitchingPhase,           /*!< \brief Number of values provided for pitching phase offset of marker. */
      nMarkerPlungingOmega,           /*!< \brief Number of values provided for angular frequency of marker. */
      nMarkerPlungingAmpl,            /*!< \brief Number of values provided for plunging amplitude of marker. */
      nRoughWall;                     /*!< \brief Number of rough walls. */
  su2double* omegaHB;                 /*!< \brief Frequency for Harmonic Balance Operator (in rad/s). */
  unsigned short nOmegaHB,            /*!< \brief Number of frequencies in Harmonic Balance Operator. */
      nMoveMotionOrigin,              /*!< \brief Number of motion origins. */
      *moveMotionOrigin;              /*!< \brief Keeps track if we should move moment origin. */
  vector<vector<vector<su2double> > > aeroelasticNp1, /*!< \brief Aeroelastic solution at time level n+1. */
      aeroelasticN,                                   /*!< \brief Aeroelastic solution at time level n. */
      aeroelasticN1;                                  /*!< \brief Aeroelastic solution at time level n-1. */
  su2double flutterSpeedIndex,                        /*!< \brief The flutter speed index. */
      plungeNaturalFrequency,                         /*!< \brief Plunging natural frequency for Aeroelastic. */
      pitchNaturalFrequency,                          /*!< \brief Pitch natural frequency for Aeroelastic. */
      airfoilMassRatio,                               /*!< \brief The airfoil mass ratio for Aeroelastic. */
      cgLocation,                                     /*!< \brief Center of gravity location for Aeroelastic. */
      radiusGyrationSquared;                          /*!< \brief The radius of gyration squared for Aeroelastic. */
  su2double *aeroelasticPlunge, /*!< \brief Value of plunging coordinate at the end of an external iteration. */
      *aeroelasticPitch;        /*!< \brief Value of pitching coordinate at the end of an external iteration. */
  unsigned short
      aeroelasticIter;      /*!< \brief Solve the aeroelastic equations every given number of internal iterations. */
  unsigned short gustType,  /*!< \brief Type of Gust. */
      gustDir;              /*!< \brief Direction of the gust */
  su2double gustWaveLength, /*!< \brief The gust wavelength. */
      gustPeriods,          /*!< \brief Number of gust periods. */
      gustAmpl,             /*!< \brief Gust amplitude. */
      gustBeginTime,        /*!< \brief Time at which to begin the gust. */
      gustBeginLoc;         /*!< \brief Location at which the gust begins. */
  /*! \brief Maximal scalar product of the normed far-field velocity vector and a space coordinate where fixed
   * turbulence quantities are set. */
  su2double turbFixedValuesMaxScalarProd;
  long visualizeCV;                   /*!< \brief Node number for the CV to be visualized */
  bool extraOutput;                   /*!< \brief Check if extra output need. */
  bool wallFunctions;                 /*!< \brief Use wall functions with the turbulence model */
  long extraHeatOutputZone;           /*!< \brief Heat solver zone with extra screen output */
  bool centrifugalForce;              /*!< \brief Application of centrifugal forces to the FE analysis */
  bool pseudoStatic;                  /*!< \brief Application of dead loads to the FE analysis */
  bool steadyRestart;                 /*!< \brief Restart from a steady state for FSI problems. */
  su2double newmarkBeta,              /*!< \brief Parameter alpha for Newmark method. */
      newmarkGamma;                   /*!< \brief Parameter delta for Newmark method. */
  unsigned short nIntCoeffs;          /*!< \brief Number of integration coeffs for structural calculations. */
  su2double* intCoeffs;               /*!< \brief Time integration coefficients for structural method. */
  unsigned short nElasticityMod,      /*!< \brief Number of different values for the elasticity modulus. */
      nPoissonRatio,                  /*!< \brief Number of different values for the Poisson ratio modulus. */
      nMaterialDensity,               /*!< \brief Number of different values for the Material density. */
      nMaterialThermalExpansion;      /*!< \brief Number of different values for thermal expansion coefficient. */
  su2double *elasticityMod,           /*!< \brief Value of the elasticity moduli. */
      *poissonRatio,                  /*!< \brief Value of the Poisson ratios. */
      *materialDensity,               /*!< \brief Value of the Material densities. */
      *materialThermalExpansion,      /*!< \brief Value of the thermal expansion coefficients. */
      materialReferenceTemperature;   /*!< \brief Value of the reference temperature for thermal expansion. */
  unsigned short nElectricField,      /*!< \brief Number of different values for the electric field in the membrane. */
      nDimElectricField;              /*!< \brief Dimensionality of the problem. */
  unsigned short nDimRefNode;         /*!< \brief Dimensionality of the vector . */
  su2double *electricFieldMod,        /*!< \brief Values of the modulus of the electric field. */
      *electricFieldDir;              /*!< \brief Direction of the electric field. */
  su2double* refNodeDisplacement;     /*!< \brief Displacement of the reference node. */
  bool rampLoad;                      /*!< \brief Apply the load with linear increases. */
  unsigned short dynamicLoadTransfer; /*!< \brief Method for dynamic load transferring. */
  bool incrementalLoad;               /*!< \brief Apply the load in increments (for nonlinear structural analysis). */
  unsigned long incLoadNincrements;   /*!< \brief Number of increments. */
  su2double rampTime;                 /*!< \brief Time until the maximum load is applied. */
  bool predictor,                     /*!< \brief Determines whether a predictor step is used. */
      relaxation;                     /*!< \brief Determines whether a relaxation step is used. */
  unsigned short predOrder;           /*!< \brief Order of the predictor for FSI applications. */
  InterfaceInterpolator kindInterpolation;  /*!< \brief type of interpolation to use for FSI applications. */
  bool conservativeInterpolation;           /*!< \brief Conservative approach for non matching mesh interpolation. */
  unsigned short numNearestNeighbors;       /*!< \brief Number of neighbors used for Nearest Neighbor interpolation. */
  RadialBasis kindRadialBasisFunction;      /*!< \brief type of radial basis function to use for radial basis FSI. */
  bool radialBasisFunctionPolynomialOption; /*!< \brief Option of whether to include polynomial terms in Radial Basis
                                               Function Interpolation or not. */
  su2double radialBasisFunctionParameter;   /*!< \brief Radial basis function parameter (radius). */
  su2double radialBasisFunctionPruneTol;    /*!< \brief Tolerance to prune the RBF interpolation matrix. */
  bool prestretch;                          /*!< \brief Read a reference geometry for optimization purposes. */
  string prestretchFEMFileName;             /*!< \brief File name for reference geometry. */
  string feaFileName;                       /*!< \brief File name for element-based properties. */
  bool feaAdvancedMode;     /*!< \brief Determine if advanced features are used from the element-based FEA analysis
                               (experimental). */
  su2double refGeomPenalty, /*!< \brief Penalty weight value for the reference geometry objective function. */
      refNodePenalty,       /*!< \brief Penalty weight value for the reference node objective function. */
      dvPenalty;            /*!< \brief Penalty weight to add a constraint to the total amount of stiffness. */
  array<su2double, 2> stressPenaltyParam = {{1.0, 20.0}}; /*!< \brief Allowed stress and KS aggregation exponent. */
  unsigned long nonphysPoints,  /*!< \brief Current number of non-physical points in the solution. */
      nonphysReconstr;          /*!< \brief Current number of non-physical reconstructions for 2nd-order upwinding. */
  su2double parMETISTolerance;  /*!< \brief Load balancing tolerance for ParMETIS. */
  long parMETISPointWgt;        /*!< \brief Load balancing weight given to points. */
  long parMETISEdgeWgt;         /*!< \brief Load balancing weight given to edges. */
  unsigned short directDiff;    /*!< \brief Direct Differentation mode. */
  bool discreteAdjoint,         /*!< \brief AD-based discrete adjoint mode. */
      discreteAdjointDebug;     /*!< \brief Discrete adjoint debug mode using tags. */
  su2double constDES;           /*!< \brief Detached Eddy Simulation Constant. */
  WindowFunction kindWindowFct; /*!< \brief Type of window (weight) function for objective functional. */
  unsigned short kindHybridRANSLES; /*!< \brief Kind of Hybrid RANS/LES. */
  unsigned short kindRoeLowDiss;    /*!< \brief Kind of Roe scheme with low dissipation for unsteady flows. */
  struct CStochBackScatParam {
    bool stochasticBackscatter;      /*!< \brief Option to include Stochastic Backscatter Model. */
    su2double sbsCdelta;             /*!< \brief Stochastic Backscatter Model lengthscale coefficient. */
    unsigned short sbsMaxIterSmooth; /*!< \brief Maximum number of smoothing iterations for the SBS model. */
    su2double sbsCtau;               /*!< \brief Stochastic Backscatter Model timescale coefficient. */
    su2double sbsCmag;               /*!< \brief Stochastic Backscatter Model intensity coefficient. */
    bool stochSourceNu; /*!< \brief Option for including stochastic source term in turbulence model equation (Stochastic
                           Backscatter Model). */
    bool stochSourceDiagnostics; /*!< \brief Option for writing diagnostics related to stochastic source terms in
                                    Langevin equations (Stochastic Backscatter Model). */
    bool stochBackscatterInBox;  /*!< \brief Option for activating the Stochastic Backscatter Model only in a bounded
                                    box. */
    su2double
        stochBackscatterBoxBounds[6]; /*!< \brief Bounds of the box where the Stochastic Backscatter Model is active. */
    su2double stochFdThreshold; /*!< \brief Shielding function lower threshold for application of Stochastic Backscatter
                                   Model. */
    su2double stochSourceRelax; /*!< \brief Relaxation factor for stochastic source term generation (Stochastic
                                   Backscatter Model). */
  } sbsParam;
  bool enforceLES;          /*!< \brief Option to enforce LES mode in hybrid RANS-LES simulations. */
  su2double lesFilterWidth; /*!< \brief LES filter width for hybrid RANS-LES simulations. */

  unsigned short nSpanWiseSections; /*!< \brief number of span-wise sections */
  unsigned short nSpanMaxAllZones;  /*!< \brief number of maximum span-wise sections for all zones */
  unsigned short* nSpanIZones;      /*!< \brief number of span-wise sections for each zones */
  bool turbMixingPlane;             /*!< \brief option for turbulent mixingplane */
  bool spatialFourier;       /*!< \brief option for computing the fourier transforms for subsonic non-reflecting BC. */
  bool relFrameSlidingPlane; /*!< \brief option for relative frame slidingplane */
  bool rampMotionFrame;      /*!< \brief option for ramping up or down the motion Frame values */
  bool rampOutlet;           /*!< \brief option for ramping up or down the outlet values */
  bool rampMUSCL;
  bool rampRotatingFrame;          /*!< \brief option for ramping up or down the motion Frame values */
  bool rampTranslationFrame;       /*!< \brief option for ramping up or down the outlet values */
  bool rampOutletMassFlow;         /*!< \brief option for ramping up or down the motion Frame values */
  bool rampOutletPressure;         /*!< \brief option for ramping up or down the outlet values */
  su2double averageMachLimit;      /*!< \brief option for turbulent mixingplane */
  su2double finalRotationRateZ;    /*!< \brief Final rotation rate Z if Ramp rotating frame is activated. */
  su2double finalTranslationRateY; /*!< \brief Final translation rate Y if Ramp translation frame is activated. */
  su2double finalOutletPressure;   /*!< \brief Final outlet pressure if Ramp outlet pressure is activated. */
  su2double finalOutletMassFlow;   /*!< \brief Final outlet mass flow rate if Ramp outlet mass flow rate is activated */
  su2double monitorOutletPressure; /*!< \brief Monitor outlet pressure if Ramp outlet pressure is activated. */
  su2double
      monitorOutletMassFlow; /*!< \brief Monitor outlet mass flow rate if ramp outlet mass flow rate is activated. */
  array<su2double, N_POLY_COEFFS> cpPolycoeffs{{0.0}}; /*!< \brief Array for specific heat polynomial coefficients. */
  array<su2double, N_POLY_COEFFS> muPolycoeffs{{0.0}}; /*!< \brief Array for viscosity polynomial coefficients. */
  array<su2double, N_POLY_COEFFS> ktPolycoeffs{
      {0.0}};        /*!< \brief Array for thermal conductivity polynomial coefficients. */
  bool hasBodyForce; /*!< \brief Flag to know if a body force is included in the formulation. */

  struct CMUSCLRampParam {
    su2double rampMUSCLPower;        /*!< \brief Exponent by which to raise the MUSCL ramp to the power of */
    MusclRampType kindMUSCLRamp;     /*!< \brief The kind of MUSCL ramp */
    unsigned long rampMUSCLCoeff[3]; /*!< \brief ramp MUSCL value coefficients for the COption class. */
  } rampMUSCLParam;
  su2double rampMUSCLValue; /*!< \brief Current value of the MUSCL ramp */
  CMGOptions mgOptions;
  /*--- Multigrid options  ---*/
  unsigned short nMGPreSmoothP{0}, nMGPostSmoothP{0}, nMGCorrecSmoothP{0};
  unsigned short *mgPreSmoothP{nullptr}, *mgPostSmoothP{nullptr}, *mgCorrecSmoothP{nullptr};
  unsigned short nMGCflScalingP{0};
  su2double* mgCflScalingP{nullptr};

  EnumStreamwisePeriodic
      kindStreamwisePeriodic;         /*!< \brief Kind of Streamwise periodic flow (pressure drop or massflow) */
  bool streamwisePeriodicTemperature; /*!< \brief Use real periodicity for Energy equation or otherwise outlet source
                                         term. */
  su2double streamwisePeriodicPressureDrop;   /*!< \brief Value of prescribed pressure drop [Pa] which results in an
                                                 artificial body force vector. */
  su2double streamwisePeriodicTargetMassFlow; /*!< \brief Value of prescribed massflow [kg/s] which results in an delta
                                                 p and therefore an artificial body force vector. */
  su2double
      streamwisePeriodicOutletHeat; /*!< /brief Heatflux boundary [W/m^2] imposed at streamwise periodic outlet. */

  su2double* freeStreamTurboNormal; /*!< \brief Direction to initialize the flow in turbomachinery computation */
  su2double restartBandwidthAgg; /*!< \brief The aggregate of the bandwidth for writing binary restarts (to be averaged
                                    later). */
  su2double maxVel2{0.0};     /*!< \brief The maximum velocity^2 in the domain for the incompressible preconditioner. */
  su2double rangePressure[2]; /*!< \brief The pressure difference pmax-pmin in the domain for the target mass flow rate
                                 scaling. */
  bool topologyOptimization;  /*!< \brief If the structural solver should consider a variable density field to penalize
                                 element stiffness. */
  string topOptimOutputFile;  /*!< \brief File to where the derivatives w.r.t. element densities will be written to. */
  su2double simpExponent;     /*!< \brief Exponent for the density-based stiffness penalization of the SIMP method. */
  su2double simpMinimumStiffness;       /*!< \brief Lower bound for the stiffness penalization of the SIMP method. */
  EnumFilterKernel* topOptimKernels;    /*!< \brief The kernels to use. */
  unsigned short topOptimNKernel;       /*!< \brief Number of kernels specified. */
  unsigned short topOptimNKernelParams; /*!< \brief Number of kernel parameters specified. */
  unsigned short topOptimNRadius;       /*!< \brief Number of radius values specified. */
  unsigned short topOptimSearchLim;     /*!< \brief Limit the maximum "logical radius" considered during filtering. */
  su2double* topOptimKernelParams;      /*!< \brief The kernel parameters. */
  su2double*
      topOptimFilterRadius; /*!< \brief Radius of the filter(s) used on the design density for topology optimization. */
  EnumProjectionFunction topOptimProjType; /*!< \brief The projection function used in topology optimization. */
  su2double topOptimProjParam;             /*!< \brief The value of the parameter for the projection function. */
  bool heatSource;                         /*!< \brief Flag to know if there is a volumetric heat source on the flow. */
  su2double valHeatSource;                 /*!< \brief Value of the volumetric heat source on the flow (W/m3). */
  su2double heatSourceRotZ;                /*!< \brief Rotation of the volumetric heat source on the Z axis. */
  RadiationModel kindRadiation;            /*!< \brief Kind of radiation model used. */
  P1Init kindP1Init;                       /*!< \brief Kind of initialization used in the P1 model. */
  su2double absorptionCoeff,               /*!< \brief Absorption coefficient of the medium (radiation). */
      scatteringCoeff;                     /*!< \brief Scattering coefficient of the medium (radiation). */
  unsigned short nMarkerEmissivity;        /*!< \brief Number of markers for which the emissivity is defined. */
  string* markerEmissivity;                /*!< \brief Wall markers with defined emissivity. */
  su2double* wallEmissivity;               /*!< \brief Emissivity of the wall. */
  bool radiation;                          /*!< \brief Determines if a radiation model is incorporated. */
  su2double cflRad;                        /*!< \brief CFL Number for the radiation solver. */

  array<su2double, 6> defaultCflAdapt; /*!< \brief Default CFL adapt param array for the COption class. */
  su2double velInit[3],                /*!< \brief initial velocity array for the COption class. */
      velInf[3],                       /*!< \brief freestream velocity array for the COption class. */
      engCyl[7],                       /*!< \brief engine box array for the COption class. */
      engVal[5],                       /*!< \brief engine box array values for the COption class. */
      jstCoeff[2],                     /*!< \brief artificial dissipation (flow) array for the COption class. */
      ffdCoeff[3],                     /*!< \brief artificial dissipation (flow) array for the COption class. */
      mixedoutCoeff[3],                /*!< \brief default mixedout algorithm coefficients for the COption class. */
      rampMotionFrameCoeff[3],         /*!< \brief ramp motion frame coefficients for the COption class. */
      rampOutletCoeff[3],              /*!< \brief ramp outlet value coefficients for the COption class. */
      jstAdjCoeff[2],                  /*!< \brief artificial dissipation (adjoint) array for the COption class. */
      meshBoxLength[3],                /*!< \brief mesh box length for the COption class. */
      meshBoxOffset[3],                /*!< \brief mesh box offset for the COption class. */
      geoLoc[2],                       /*!< \brief SU2_GEO section locations array for the COption class. */
      distortion[2],                   /*!< \brief SU2_GEO section locations array for the COption class. */
      eaLim[3],                        /*!< \brief equivalent area limit array for the COption class. */
      gridFix[6],                      /*!< \brief fixed grid (non-deforming region) array for the COption class. */
      ffdAxis[3],                      /*!< \brief FFD axis for the COption class. */
      incCrit[3],                      /*!< \brief incremental criteria array for the COption class. */
      extrarelfac[2],                  /*!< \brief extra relaxation factor for Giles BC in the COption class. */
      sineloadCoeff[3],                /*!< \brief values for a sine load. */
      bodyForce[3],                    /*!< \brief body force vector for the COption class. */
      nacelleLocation[5],              /*!< \brief Location of the nacelle. */
      hsAxes[3],   /*!< \brief principal axes (x, y, z) of the ellipsoid containing the heat source. */
      hsCenter[3]; /*!< \brief position of the center of the heat source. */

  UPWIND riemannSolverFEM; /*!< \brief Riemann solver chosen for the DG method. */
  su2double
      quadratureFactorStraight; /*!< \brief Factor applied during quadrature of elements with a constant Jacobian. */
  su2double
      quadratureFactorCurved; /*!< \brief Factor applied during quadrature of elements with a non-constant Jacobian. */
  su2double quadratureFactorTimeADERDG; /*!< \brief Factor applied during quadrature in time for ADER-DG. */
  su2double thetaInteriorPenaltyDGFEM;  /*!< \brief Factor for the symmetrizing terms in the DG discretization of the
                                           viscous fluxes. */
  unsigned short byteAlignmentMatMul;   /*!< \brief Number of bytes in the vectorization direction for the matrix
                                           multiplication. Multipe of 64. */
  unsigned short sizeMatMulPadding;     /*!< \brief The matrix size in the vectorization direction padded to a multiple
                                           of 8. Computed from byteAlignmentMatMul. */
  bool computeEntropy;                  /*!< \brief Whether or not to compute the entropy in the fluid model. */
  bool useLumpedMassMatrixDGFEM;        /*!< \brief Whether or not to use the lumped mass matrix for DGFEM. */
  bool jacobianSpatialDiscretizationOnly; /*!< \brief Flag to know if only the exact Jacobian of the spatial
                                             discretization must be computed. */
  bool computeAverage; /*!< \brief Whether or not to compute averages for unsteady simulations in FV or DG solver. */
  unsigned short commLevel;                      /*!< \brief Level of MPI communications to be performed. */
  VerificationSolution kindVerificationSolution; /*!< \brief Verification solution for accuracy assessment. */

  bool timeDomain;          /*!< \brief Determines if the multizone problem is solved in time-domain */
  unsigned long nOuterIter, /*!< \brief Determines the number of outer iterations in the multizone problem */
      nInnerIter,           /*!< \brief Determines the number of inner iterations in each multizone block */
      nTimeIter,            /*!< \brief Determines the number of time iterations in the multizone problem */
      nIter,                /*!< \brief Determines the number of pseudo-time iterations in a single-zone problem */
      restartIter;          /*!< \brief Determines the restart iteration in the multizone problem */
  su2double timeStep;       /*!< \brief Determines the time step for the multizone problem */
  su2double maxTime;        /*!< \brief Determines the maximum time for the time-domain problems */

  unsigned long historyWrtFreq[3], /*!< \brief Array containing history writing frequencies for timer iter, outer iter,
                                      inner iter */
      screenWrtFreq[3]; /*!< \brief Array containing screen writing frequencies for timer iter, outer iter, inner iter
                         */
  OutputType* volumeOutputFiles;           /*!< \brief File formats to output */
  unsigned short nVolumeOutputFiles = 0;   /*!< \brief Number of File formats to output */
  unsigned short nVolumeOutputFrequencies; /*!< \brief Number of frequencies for the volume outputs */
  unsigned long* volumeOutputFrequencies;  /*!< \brief list containing the writing frequencies */

  bool multizoneMesh;                /*!< \brief Determines if the mesh contains multiple zones. */
  bool wrtZoneConv;                  /*!< \brief Write the convergence history of each individual zone to screen. */
  bool wrtZoneHist;                  /*!< \brief Write the convergence history of each individual zone to file. */
  bool specialOutput,                /*!< \brief Determines if the special output is written. */
      wrtForcesBreakdown;            /*!< \brief Determines if the forces breakdown file is written. */
  string *screenOutput,              /*!< \brief Kind of the screen output. */
      *historyOutput, *volumeOutput; /*!< \brief Kind of the output printed to the history file. */
  unsigned short nScreenOutput,      /*!< \brief Number of screen output variables (max: 6). */
      nHistoryOutput, nVolumeOutput; /*!< \brief Number of variables printed to the history file. */
  bool multizoneResidual;            /*!< \brief Determines if memory should be allocated for the multizone residual. */
  SSTParsedOptions sstParsedOptions; /*!< \brief Additional parameters for the SST turbulence model. */
  SAParsedOptions saParsedOptions;   /*!< \brief Additional parameters for the SA turbulence model. */
  LMParsedOptions lmParsedOptions;   /*!< \brief Additional parameters for the LM transition model. */
  su2double uqDeltaB;                /*!< \brief Parameter used to perturb eigenvalues of Reynolds Stress Matrix */
  unsigned short eigValComp;         /*!< \brief Parameter used to determine type of eigenvalue perturbation */
  su2double uqUrlx;                  /*!< \brief Under-relaxation factor */
  bool uqPermute;                    /*!< \brief Permutation of eigenvectors */

  unsigned long pastixFactFreq; /*!< \brief (Re-)Factorization frequency for PaStiX */
  unsigned short pastixVerbLvl; /*!< \brief Verbosity level for PaStiX */
  unsigned short pastixFillLvl; /*!< \brief Fill level for PaStiX ILU */

  string caseName; /*!< \brief Name of the current case */

  unsigned long
      edgeColorGroupSize; /*!< \brief Size of the edge groups colored for OpenMP parallelization of edge loops. */
  bool edgeColoringRelaxDiscAdj; /*!< \brief Allow fallback to smaller edge color group sizes and use more colors for
                                    the discrete adjoint. */

  unsigned short rcmNumSeeds; /*!< \brief Number of concurrent BFS fronts used to build the RCM reordering. */

  InletSpanwiseInterp
      kindInletInterpolationFunction; /*!brief type of spanwise interpolation function to use for the inlet face. */
  InletInterpType kindInletInterpolationType; /*!brief type of spanwise interpolation data to use for the inlet face. */
  bool printInletInterpolatedData;            /*!brief option for printing the interpolated data file. */

  /*--- libROM configure options ---*/
  bool libROM;                /*!< \brief Toggle saving to libROM. */
  string libROMbaseFileName;  /*!< \brief Base filename for libROM file saving. */
  PodKind podBasisGen;        /*!< \brief Type of POD basis generation (static or incremental). */
  unsigned short maxBasisDim, /*!< \brief Maximum number of POD basis dimensions. */
      romSaveFreq;            /*!< \brief Frequency of unsteady time steps to save. */

  unsigned short nSpecies = 0; /*!< \brief Number of transported species equations (for NEMO and species transport)*/

  /* other NEMO configure options*/
  unsigned short nSpeciesCatWall,     /*!< \brief No. of species for a catalytic wall. */
      nSpeciesInlet,                  /*!< \brief No. of species for NEMO inlet. */
      iWallCatalytic,                 /*!< \brief Iterator over catalytic walls. */
      nWallCatalytic;                 /*!< \brief No. of catalytic walls. */
  su2double *gasComposition,          /*!< \brief Initial mass fractions of flow [dimensionless]. */
      *supercatalyticWallComposition, /*!< \brief Supercatalytic wall mass fractions [dimensionless]. */
      pnormHeat;                      /*!< \brief pnorm for heat-flux. */
  bool frozen,                        /*!< \brief Flag for determining if mixture is frozen. */
      ionization,                     /*!< \brief Flag for determining if free electron gas is in the mixture. */
      vtTransferResLimit, /*!< \brief Flag for determining if residual limiting for source term VT-transfer is used. */
      monoatomic,         /*!< \brief Flag for monoatomic mixture. */
      supercatalyticWall; /*!< \brief Flag for supercatalytic wall. */
  string gasModel,        /*!< \brief Gas Model. */
      *wallCatalytic;     /*!< \brief Pointer to catalytic walls. */
  TRANSCOEFFMODEL kindTransCoeffModel; /*!< \brief Transport coefficient Model for NEMO solver. */
  su2double catalyticEfficiency;       /*!< \brief Wall catalytic efficiency. */
  su2double* inletMassFrac;            /*!< \brief Specified Mass fraction vectors for NEMO inlet boundaries. */
  su2double inletTemperatureVe;        /*!< \brief Specified Tve for supersonic inlet boundaries (NEMO solver). */

  /*--- Additional species solver options ---*/
  bool speciesClipping;          /*!< \brief Boolean that activates solution clipping for scalar transport. */
  su2double* speciesClippingMax; /*!< \brief Maximum value of clipping for scalar transport. */
  su2double* speciesClippingMin; /*!< \brief Minimum value of clipping for scalar transport. */
  unsigned short nSpeciesClippingMax, nSpeciesClippingMin; /*!< \brief Number of entries of SPECIES_CLIPPING_MIN/MAX */
  bool speciesStrongBC;        /*!< \brief Boolean whether strong BC's are used for in- outlet of the species solver. */
  su2double* speciesInit;      /*!< \brief Initial uniform value for scalar transport. */
  unsigned short nSpeciesInit; /*!< \brief Number of entries of SPECIES_INIT */

  /*--- Additional flamelet solver options ---*/
  FluidFlameletParsedOptions flameletParsedOptions; /*!< \brief Additional flamelet solver options */

  /*!
   * \brief Set the default values of config options not set in the config file using another config object.
   * \param config - Config object to use the default values from.
   */
  void SetDefaultFromConfig(CConfig* config);

  /*!
   * \brief Set default values for all options not yet set.
   */
  void SetDefault();

  /*--- all_options is a map containing all of the options. This is used during config file parsing
   to track the options which have not been set (so the default values can be used). Without this map
   there would be no list of all the config file options. ---*/

  map<string, bool> allOptions;

  /*--- brief param is a map from the option name (config file string) to its decoder (the specific child
   class of COptionBase that turns the string into a value) ---*/

  map<string, COptionBase*> optionMap;

  // All of the addXxxOptions take in the name of the option, and a reference to the field of that option
  // in the option structure. Depending on the specific type, it may take in a default value, and may
  // take in extra options. The addXxxOptions mostly follow the same pattern, so please see addDoubleOption
  // for detailed comments.
  //
  // List options are those that can be an unknown number of elements, and also take in a reference to
  // an integer. This integer will be populated with the number of elements of that type unmarshaled.
  //
  // Array options are those with a fixed number of elements.
  //
  // List and Array options should also be able to be specified with the string "NONE" indicating that there
  // are no elements. This allows the option to be present in a config file but left blank.

  /*!< \brief addDoubleOption creates a config file parser for an option with the given name whose
   value can be represented by a su2double.*/

  void AddDoubleOption(const string& name, su2double& optionField, su2double defaultValue);

  void AddStringOption(const string& name, string& optionField, string defaultValue);

  void AddIntegerOption(const string& name, int& optionField, int defaultValue);

  void AddUnsignedLongOption(const string& name, unsigned long& optionField, unsigned long defaultValue);

  void AddUnsignedShortOption(const string& name, unsigned short& optionField, unsigned short defaultValue);

  void AddLongOption(const string& name, long& optionField, long defaultValue);

  void AddBoolOption(const string& name, bool& optionField, bool defaultValue);

  // enum types work differently than all of the others because there are a small number of valid
  // string entries for the type. One must also provide a list of all the valid strings of that type.
  template <class Tenum, class Tfield>
  void AddEnumOption(const string name, Tfield& optionField, const map<string, Tenum>& enumMap, Tenum defaultValue);

  // input_size is the number of options read in from the config file
  template <class Tenum, class Tfield>
  void AddEnumListOption(const string name, unsigned short& inputSize, Tfield*& optionField,
                         const map<string, Tenum>& enumMap);

  void AddDoubleArrayOption(const string& name, int size, bool allowFewer, su2double* optionField);

  void AddUShortArrayOption(const string& name, int size, bool allowFewer, unsigned short* optionField);

  void AddULongArrayOption(const string& name, int size, bool allowFewer, unsigned long* optionField);

  void AddDoubleListOption(const string& name, unsigned short& size, su2double*& optionField);

  void AddShortListOption(const string& name, unsigned short& size, short*& optionField);

  void AddUShortListOption(const string& name, unsigned short& size, unsigned short*& optionField);

  void AddULongListOption(const string& name, unsigned short& size, unsigned long*& optionField);

  void AddStringListOption(const string& name, unsigned short& numMarker, string*& optionField);

  void AddConvectOption(const string& name, unsigned short& spaceField, CENTERED& centeredField, UPWIND& upwindField);

  void AddConvectFEMOption(const string& name, unsigned short& spaceField, unsigned short& femField);

  void AddMathProblemOption(const string& name, bool& continuousAdjoint, const bool& continuousAdjointDefault,
                            bool& discreteAdjoint, const bool& discreteAdjointDefault, bool& restartFlow,
                            const bool& restartFlowDefault);

  void AddDVParamOption(const string& name, unsigned short& nDVField, su2double**& paramDV, string*& ffdTag,
                        unsigned short*& designVariable);

  void AddDVValueOption(const string& name, unsigned short*& nDVValueField, su2double**& valueDV,
                        unsigned short& nDVField, su2double**& paramDV, unsigned short*& designVariable);

  void AddFFDDefOption(const string& name, unsigned short& nFFDField, su2double**& coordFFD, string*& ffdTag);

  void AddFFDDegreeOption(const string& name, unsigned short& nFFDField, unsigned short**& degreeFFD);

  void AddStringDoubleListOption(const string& name, unsigned short& listSize, string*& stringField,
                                 su2double*& doubleField);

  void AddInletOption(const string& name, unsigned short& nMarkerInlet, string*& markerInlet, su2double*& ttotal,
                      su2double*& ptotal, su2double**& flowDir);

  void AddInletSpeciesOption(const string& name, unsigned short& nMarkerInletSpecies, string*& markerInletSpecies,
                             su2double**& inletSpeciesVal, unsigned short& nSpeciesPerInlet);

  void AddInletTurbOption(const string& name, unsigned short& nMarkerInletTurb, string*& markerInletTurb,
                          su2double**& turbProperties, unsigned short& nTurbProperties);

  template <class Tenum>
  void AddRiemannOption(const string name, unsigned short& nMarkerRiemann, string*& markerRiemann,
                        unsigned short*& optionField, const map<string, Tenum>& enumMap, su2double*& var1,
                        su2double*& var2, su2double**& flowDir);

  template <class Tenum>
  void AddGilesOption(const string name, unsigned short& nMarkerGiles, string*& markerGiles,
                      unsigned short*& optionField, const map<string, Tenum>& enumMap, su2double*& var1,
                      su2double*& var2, su2double**& flowDir, su2double*& relaxfactor1, su2double*& relaxfactor2);

  template <class Tenum>
  void AddWallSpeciesOption(const string name, unsigned short& nMarkerWallSpecies, string*& markerWallSpecies,
                            WallSpeciesType**& optionField, const map<string, Tenum>& enumMap, su2double**& value,
                            unsigned short& nSpeciesPerWall);

  void AddExhaustOption(const string& name, unsigned short& nMarkerExhaust, string*& markerExhaust, su2double*& ttotal,
                        su2double*& ptotal);

  void AddPeriodicOption(const string& name, unsigned short& nMarkerPerBound, string*& markerPerBound,
                         string*& markerPerDonor, su2double**& rotCenter, su2double**& rotAngles,
                         su2double**& translation);

  void AddTurboPerfOption(const string& name, unsigned short& nMarkerTurboPerf, string*& markerTurboBoundIn,
                          string*& markerTurboBoundOut, string*& markerTurbomachinery);

  void AddActDiskOption(const string& name, unsigned short& nMarkerActDiskInlet, unsigned short& nMarkerActDiskOutlet,
                        string*& markerActDiskInlet, string*& markerActDiskOutlet, su2double**& actDiskPressJump,
                        su2double**& actDiskTempJump, su2double**& actDiskOmega);

  void AddActDiskBemOption(const string& name, unsigned short& nMarkerActDiskBemInlet,
                           unsigned short& nMarkerActDiskBemOutlet, string*& markerActDiskBemInlet,
                           string*& markerActDiskBemOutlet, su2double**& actDiskBemX, su2double**& actDiskBemY,
                           su2double**& actDiskBemZ);

  void AddWallFunctionOption(const string& name, unsigned short& listSize, string*& stringField, WallFunctions*& kindWF,
                             unsigned short**& intInfoWF, su2double**& doubleInfoWF);

  void AddPythonOption(const string& name);

 public:
  /*!
   * \brief Tags for the different fields in a restart file.
   */
  vector<string> fields;

  /*!
   * \brief Constructor of the class which reads the input file.
   */
  CConfig(char caseFilename[MAX_STRING_SIZE], Su2Component software, bool verbHigh);

  /*!
   * \brief Constructor of the class which takes an istream buffer containing the config options.
   */
  CConfig(istream& caseBuffer, Su2Component software, bool verbHigh);

  /*!
   * \brief Constructor of the class which reads the input file and uses default options from another config.
   */
  CConfig(CConfig* config, char caseFilename[MAX_STRING_SIZE], Su2Component software, unsigned short valIZone,
          unsigned short valNZone, bool verbHigh);

  /*!
   * \brief Constructor of the class which reads the input file.
   */
  CConfig(char caseFilename[MAX_STRING_SIZE], Su2Component software);

  /*!
   * \brief Constructor of the class which reads the input file.
   */
  CConfig(char caseFilename[MAX_STRING_SIZE], CConfig* config);

  /*!
   * \brief Destructor of the class.
   */
  ~CConfig(void);

  /*!
   * \brief Initialize common fields of the config structure.
   */
  void Init();

  /*!
   * \brief Set the number of zones
   */
  void SetnZone();

  /*!
   * \brief Set the physical dimension of the problem
   */
  void SetnDim();

  /*!
   * \brief Print the header to screen
   * \param software - Kind of software component
   */
  void SetHeader(Su2Component software) const;

  /*!
   * \brief Get the MPI communicator of SU2.
   * \return MPI communicator of SU2.
   */
  SU2_MPI::Comm GetMPICommunicator() const;

  /*!
   * \brief Set the MPI communicator for SU2.
   * \param[in] communicator - MPI communicator for SU2.
   */
  void SetMPICommunicator(SU2_MPI::Comm communicator);

  /*!
   * \brief Helper function, which checks and opens a binary SU2 file.
   * \param[in] meshFilename - Name of the file with the grid information.
   * \param[in] readnDim = Whether or not nDim must be read. If false nZone is read.
   * \return Number of dimensions or number of zones in the grid.
   */
  static unsigned short CheckOpenSU2BinFile(const string& meshFilename, bool readnDim);

  /*!
   * \brief Gets the number of zones in the mesh file.
   * \param[in] meshFilename - Name of the file with the grid information.
   * \param[in] format - Format of the file with the grid information.
   * \return Total number of zones in the grid file.
   */
  static unsigned short GetnZone(const string& meshFilename, unsigned short format);

  /*!
   * \brief Gets the number of dimensions in the mesh file
   * \param[in] meshFilename - Name of the file with the grid information.
   * \param[in] format - Format of the file with the grid information.
   * \return Total number of domains in the grid file.
   */
  static unsigned short GetnDim(const string& meshFilename, unsigned short format);

  /*!
   * \brief Initializes pointers to null
   */
  void SetPointersNull(void);

  /*!
   * \brief breaks an input line from the config file into a set of tokens
   * \param[in] str - the input line string
   * \param[out] optionName - the name of the option found at the beginning of the line
   * \param[out] optionValue - the tokens found after the "=" sign on the line
   * \return false if the line is empty or a commment, true otherwise
   */
  bool TokenizeString(string& str, string& optionName, vector<string>& optionValue);

  /*!
   * \brief Get reference origin for moment computation.
   * \param[in] marker - the marker we are monitoring.
   * \return Reference origin (in cartesians coordinates) for moment computation.
   */
  std::array<su2double, 3> GetRefOriginMoment(unsigned short marker) const {
    std::array<su2double, 3> refOriginMoment{{0.0}};
    if (marker < nMarkerMonitoring) {
      refOriginMoment[0] = refOriginMomentX[marker];
      refOriginMoment[1] = refOriginMomentY[marker];
      refOriginMoment[2] = refOriginMomentZ[marker];
    }
    return refOriginMoment;
  }

  /*!
   * \brief Get reference origin x-coordinate for moment computation.
   * \param[in] marker - the marker we are monitoring.
   * \return Reference origin x-coordinate (in cartesians coordinates) for moment computation.
   */
  su2double GetRefOriginMomentX(unsigned short marker) const { return refOriginMomentX[marker]; }

  /*!
   * \brief Get reference origin y-coordinate for moment computation.
   * \param[in] marker - the marker we are monitoring.
   * \return Reference origin y-coordinate (in cartesians coordinates) for moment computation.
   */
  su2double GetRefOriginMomentY(unsigned short marker) const { return refOriginMomentY[marker]; }

  /*!
   * \brief Get reference origin z-coordinate for moment computation.
   * \param[in] marker - the marker we are monitoring.
   * \return Reference origin z-coordinate (in cartesians coordinates) for moment computation.
   */
  su2double GetRefOriginMomentZ(unsigned short marker) const { return refOriginMomentZ[marker]; }

  /*!
   * \brief Set reference origin x-coordinate for moment computation.
   * \param[in] marker - the marker we are monitoring.
   * \param[in] origin - New x-coordinate of the mesh motion origin.
   */
  void SetRefOriginMomentX(unsigned short marker, su2double origin) { refOriginMomentX[marker] = origin; }

  /*!
   * \brief Set reference origin y-coordinate for moment computation.
   * \param[in] marker - the marker we are monitoring.
   * \param[in] origin - New y-coordinate of the mesh motion origin.
   */
  void SetRefOriginMomentY(unsigned short marker, su2double origin) { refOriginMomentY[marker] = origin; }

  /*!
   * \brief Set reference origin z-coordinate for moment computation.
   * \param[in] marker - the marker we are monitoring.
   * \param[in] origin - New z-coordinate of the mesh motion origin.
   */
  void SetRefOriginMomentZ(unsigned short marker, su2double origin) { refOriginMomentZ[marker] = origin; }

  /*!
   * \brief Get index of the upper and lower horizontal plane.
   * \param[in] index - 0 means upper surface, and 1 means lower surface.
   * \return Index of the upper and lower surface.
   */
  string GetPlaneTag(unsigned short index) const { return planeTag[index]; }

  /*!
   * \brief Get the integration limits for the equivalent area computation.
   * \param[in] index - 0 means x_min, and 1 means x_max.
   * \return Integration limits for the equivalent area computation.
   */
  su2double GetEAIntLimit(unsigned short index) const { return eaLim[index]; }

  /*!
   * \brief Get the integration limits for the equivalent area computation.
   * \param[in] index - 0 means x_min, and 1 means x_max.
   * \return Integration limits for the equivalent area computation.
   */
  su2double GetEAScaleFactor(void) const { return eaScaleFactor; }

  /*!
   * \brief Get the limit value for the adjoint variables.
   * \return Limit value for the adjoint variables.
   */
  su2double GetAdjointLimit(void) const { return adjointLimit; }

  /*!
   * \brief Get the coordinates where of the box where the grid is going to be deformed.
   * \return Coordinates where of the box where the grid is going to be deformed.
   */
  const su2double* GetHoldGridFixedCoord(void) const { return gridFix; }

  /*!
   * \brief Get the values of subsonic engine.
   * \return Values of subsonic engine.
   */
  const su2double* GetSubsonicEngineValues(void) const { return engVal; }

  /*!
   * \brief Get the cycle of a subsonic engine.
   * \return Cyl of a subsonic engine.
   */
  const su2double* GetSubsonicEngineCyl(void) const { return engCyl; }

  /*!
   * \brief Get the distortion rack.
   * \return Distortion rack.
   */
  const su2double* GetDistortionRack(void) const { return distortion; }

  /*!
   * \brief Get Description of the geometry to be analyzed
   */
  unsigned short GetGeoDescription(void) const { return geoDescription; }

  /*!
   * \brief Creates a tecplot file to visualize the partition made by the DDC software.
   * \return <code>TRUE</code> if the partition is going to be plotted; otherwise <code>FALSE</code>.
   */
  bool GetExtraOutput(void) const { return extraOutput; }

  /*!
   * \brief Heat solver zone with extra screen output.
   * \return Heat solver zone with extra screen output.
   */
  long GetExtraHeatOutputZone(void) const { return extraHeatOutputZone; }

  /*!
   * \brief Get the value of the Mach number (velocity divided by speed of sound).
   * \return Value of the Mach number.
   */
  su2double GetMach(void) const { return mach; }

  /*!
   * \brief Get the value of the Gamma of fluid (ratio of specific heats).
   * \return Value of the constant: Gamma
   */
  su2double GetGamma(void) const { return gamma; }

  /*!
   * \brief Get the value of the Confinement Parameter.
   * \return Value of the constant: Confinement Parameter
   */
  su2double GetConfinementParam(void) const { return confinementParam; }

  /*!
   * \brief Get the values of the CFL adaption parameters.
   * \return Value of CFL adaption parameter
   */
  su2double GetCFLAdaptParam(unsigned short index) const { return cflAdaptParam[index]; }

  /*!
   * \brief Get the value of the CFL adaption flag.
   * \return <code>TRUE</code> if CFL adaption is active; otherwise <code>FALSE</code>.
   */
  bool GetCFLAdapt(void) const { return cflAdapt; }

  /*!
   * \brief Get the outlier mitigation parameters.
   */
  const unsigned long* GetOutlierMitigationParam() const { return outlierMitigationParam; }

  /*!
   * \brief Get the value of the limits for the sections.
   * \return Value of the limits for the sections.
   */
  su2double GetStationsBounds(unsigned short var) const { return geoLoc[var]; }

  /*!
   * \brief Get the value of the vector that connects the cartesian axis with a sherical or cylindrical one.
   * \return Coordinate of the Axis.
   */
  su2double GetFFDAxis(unsigned short var) const { return ffdAxis[var]; }

  /*!
   * \brief Get the value of the bulk modulus.
   * \return Value of the bulk modulus.
   */
  su2double GetBulkModulus(void) const { return bulkModulus; }

  /*!
   * \brief Get the epsilon^2 multiplier for Beta in the incompressible preconditioner.
   * \return Value of the epsilon^2 multiplier for Beta in the incompressible preconditioner.
   */
  su2double GetBetaFactor(void) const { return betaFactor; }

  /*!
   * \brief Get the value of specific gas constant.
   * \return Value of the constant: Gamma
   */
  su2double GetGasConstant(void) const { return gasConstant; }

  /*!
   * \brief Get the value of specific gas constant.
   * \return Value of the constant: Gamma
   */
  su2double GetGasConstantND(void) const { return gasConstantND; }

  /*!
   * \brief Get the value of the molecular weight for an incompressible ideal gas (g/mol).
   * \return Value of the molecular weight for an incompressible ideal gas (g/mol).
   */
  su2double GetMolecularWeight(unsigned short index = 0) const { return molecularWeight[index]; }

  /*!
   * \brief Get the value of specific heat at constant pressure.
   * \return Value of the constant: Cp
   */
  su2double GetSpecificHeatCp(unsigned short index = 0) const { return specificHeatCp[index]; }

  /*!
   * \brief Get the non-dimensional value of specific heat at constant pressure.
   * \return Value of the non-dim. constant: Cp
   */
  su2double GetSpecificHeatCpND(unsigned short index = 0) const { return specificHeatCp[index] / gasConstantRef; }

  /*!
   * \brief Get the value of wall temperature.
   * \return Value of the constant: Temperature
   */
  su2double GetWallTemperature(void) const { return wallTemperature; }

  /*!
   * \brief Get the p-norm for heat-flux objective functions (adjoint problem).
   * \return Value of the heat flux p-norm
   */
  su2double GetPnormHeat(void) const { return pnormHeat; }

  /*!
   * \brief Get the reference value for the specific gas constant.
   * \return Reference value for the specific gas constant.
   */
  su2double GetGasConstantRef(void) const { return gasConstantRef; }

  /*!
   * \brief Get the reference value for the heat flux.
   * \return Reference value for the heat flux.
   */
  su2double GetHeatFluxRef(void) const { return heatFluxRef; }

  /*!
   * \brief Get the value of the freestream temperature.
   * \return Freestream temperature.
   */
  su2double GetTemperatureFreeStream(void) const { return temperatureFreeStream; }
  /*!
   * \brief Get the value of the freestream vibrational-electronic temperature.
   * \return Freestream vibe-el temperature.
   */
  su2double GetTemperatureVeFreeStream(void) const { return temperatureVeFreeStream; }

  /*!
   * \brief Get the value of the freestream energy.
   * \return Freestream energy.
   */
  su2double GetEnergyFreeStream(void) const { return energyFreeStream; }

  /*!
   * \brief Get the value of the freestream viscosity.
   * \return Freestream viscosity.
   */
  su2double GetViscosityFreeStream(void) const { return viscosityFreeStream; }

  /*!
   * \brief Get the value of the freestream thermal conductivity.
   * \return Freestream thermal conductivity.
   */
  su2double GetThermalConductivityFreeStream(void) const { return thermalConductivityFreeStream; }

  /*!
   * \brief Get the value of the freestream heat capacity at constant pressure.
   * \return Freestream heat capacity at constant pressure.
   */
  su2double GetSpecificHeatCpFreeStream(void) const { return specificHeatCpFreeStream; }

  /*!
   * \brief Get the value of the freestream density.
   * \return Freestream density.
   */
  su2double GetDensityFreeStream(void) const { return densityFreeStream; }

  /*!
   * \brief Get the magnitude of the free-stream velocity of the fluid.
   * \return Magnitude of the free-stream velocity.
   */
  su2double GetModVelFreeStream(void) const { return modVelFreeStream; }

  /*!
   * \brief Get the non-dimensional magnitude of the free-stream velocity of the fluid.
   * \return Non-dimensional magnitude of the free-stream velocity.
   */
  su2double GetModVelFreeStreamND(void) const { return modVelFreeStreamND; }

  /*!
   * \brief Get the value of the laminar Prandtl number.
   * \return Laminar Prandtl number.
   */
  su2double GetPrandtlLam(unsigned short index = 0) const { return prandtlLam[index]; }

  /*!
   * \brief Get the value of the turbulent Prandtl number.
   * \return Turbulent Prandtl number.
   */
  su2double GetPrandtlTurb(unsigned short index = 0) const { return prandtlTurb[index]; }

  /*!
   * \brief Get the value of the von Karman constant kappa for turbulence wall modeling.
   * \return von Karman constant.
   */
  su2double GetwallModelKappa() const { return wallModelKappa; }

  /*!
   * \brief Get the value of the max. number of Newton iterations for turbulence wall modeling.
   * \return Max number of iterations.
   */
  unsigned short GetwallModelMaxIter() const { return wallModelMaxIter; }

  /*!
   * \brief Get the value of the relaxation factor for turbulence wall modeling.
   * \return Relaxation factor.
   */
  su2double GetwallModelRelFac() const { return wallModelRelFac; }

  /*!
   * \brief Get the value of the minimum Y+ value below which the wall function is deactivated.
   * \return Minimum Y+ value.
   */
  su2double GetwallModelMinYPlus() const { return wallModelMinYplus; }

  /*!
   * \brief Get the value of the wall model constant B for turbulence wall modeling.
   * \return Wall model constant B.
   */
  su2double GetwallModelB() const { return wallModelB; }

  /*!
   * \brief Get the value of the thermal diffusivity for solids.
   * \return Thermal conductivity (solid).
   */
  su2double GetThermalDiffusivity(void) const { return thermalDiffusivity; }

  /*!
   * \brief Get the value of the reference length for non-dimensionalization.
   *        This value should always be 1 internally, and is not user-specified.
   * \return Reference length for non-dimensionalization.
   */
  su2double GetLengthRef(void) const { return lengthRef; }

  /*!
   * \brief Get the value of the reference pressure for non-dimensionalization.
   * \return Reference pressure for non-dimensionalization.
   */
  su2double GetPressureRef(void) const { return pressureRef; }

  /*!
   * \brief Get the value of the reference energy for non-dimensionalization.
   * \return Reference energy for non-dimensionalization.
   */
  su2double GetEnergyRef(void) const { return energyRef; }

  /*!
   * \brief Get the value of the reference temperature for non-dimensionalization.
   * \return Reference temperature for non-dimensionalization.
   */
  su2double GetTemperatureRef(void) const { return temperatureRef; }

  /*!
   * \brief Get the value of the reference temperature for non-dimensionalization.
   * \return Reference temperature for non-dimensionalization.
   */
  su2double GetTemperatureVeRef(void) const { return temperatureVeRef; }

  /*!
   * \brief Get the value of the reference density for non-dimensionalization.
   * \return Reference density for non-dimensionalization.
   */
  su2double GetDensityRef(void) const { return densityRef; }

  /*!
   * \brief Get the value of the reference velocity for non-dimensionalization.
   * \return Reference velocity for non-dimensionalization.
   */
  su2double GetVelocityRef(void) const { return velocityRef; }

  /*!
   * \brief Get the value of the reference time for non-dimensionalization.
   * \return Reference time for non-dimensionalization.
   */
  su2double GetTimeRef(void) const { return timeRef; }

  /*!
   * \brief Get the value of the reference viscosity for non-dimensionalization.
   * \return Reference viscosity for non-dimensionalization.
   */
  su2double GetViscosityRef(void) const { return viscosityRef; }

  /*!
   * \brief Get the value of the reference viscosity for non-dimensionalization.
   * \return Reference viscosity for non-dimensionalization.
   */
  su2double GetHighliteArea(void) const { return highliteArea; }

  /*!
   * \brief Get the value of the reference viscosity for non-dimensionalization.
   * \return Reference viscosity for non-dimensionalization.
   */
  su2double GetFanPolyEff(void) const { return fanPolyEff; }

  /*!
   * \brief Get the value of the reference thermal conductivity for non-dimensionalization.
   * \return Reference thermal conductivity for non-dimensionalization.
   */
  su2double GetThermalConductivityRef(void) const { return thermalConductivityRef; }

  /*!
   * \brief Get the value of the reference angular velocity for non-dimensionalization.
   * \return Reference angular velocity for non-dimensionalization.
   */
  su2double GetOmegaRef(void) const { return omegaRef; }

  /*!
   * \brief Get the value of the reference force for non-dimensionalization.
   * \return Reference force for non-dimensionalization.
   */
  su2double GetForceRef(void) const { return forceRef; }

  /*!
   * \brief Get the value of the non-dimensionalized freestream pressure.
   * \return Non-dimensionalized freestream pressure.
   */
  su2double GetPressureFreeStream(void) const { return pressureFreeStream; }

  /*!
   * \brief Get the value of the non-dimensionalized freestream pressure.
   * \return Non-dimensionalized freestream pressure.
   */
  su2double GetPressureFreeStreamND(void) const { return pressureFreeStreamND; }

  /*!
   * \brief Get the value of the thermodynamic pressure.
   * \return Thermodynamic pressure.
   */
  su2double GetPressureThermodynamic(void) const { return pressureThermodynamic; }

  /*!
   * \brief Get the value of the non-dimensionalized thermodynamic pressure.
   * \return Non-dimensionalized thermodynamic pressure.
   */
  su2double GetPressureThermodynamicND(void) const { return pressureThermodynamicND; }

  /*!
   * \brief Get the vector of the dimensionalized freestream velocity.
   * \return Dimensionalized freestream velocity vector.
   */
  su2double* GetVelocityFreeStream(void) { return velInf; }
  const su2double* GetVelocityFreeStream(void) const { return velInf; }

  /*!
   * \brief Get the value of the non-dimensionalized freestream temperature.
   * \return Non-dimensionalized freestream temperature.
   */
  su2double GetTemperatureFreeStreamND(void) const { return temperatureFreeStreamND; }

  /*!
   * \brief Get the value of the non-dimensionalized vibrational-electronic freestream temperature.
   * \return Non-dimensionalized vibrational-electronic freestream temperature.
   */
  su2double GetTemperatureVeFreeStreamND(void) const { return temperatureVeFreeStreamND; }

  /*!
   * \brief Get the value of the non-dimensionalized freestream density.
   * \return Non-dimensionalized freestream density.
   */
  su2double GetDensityFreeStreamND(void) const { return densityFreeStreamND; }

  /*!
   * \brief Get the vector of the non-dimensionalized freestream velocity.
   * \return Non-dimensionalized freestream velocity vector.
   */
  su2double* GetVelocityFreeStreamND(void) { return velocityFreeStreamND; }
  const su2double* GetVelocityFreeStreamND(void) const { return velocityFreeStreamND; }

  /*!
   * \brief Get the value of the non-dimensionalized freestream energy.
   * \return Non-dimensionalized freestream energy.
   */
  su2double GetEnergyFreeStreamND(void) const { return energyFreeStreamND; }

  /*!
   * \brief Get the value of the non-dimensionalized freestream viscosity.
   * \return Non-dimensionalized freestream viscosity.
   */
  su2double GetViscosityFreeStreamND(void) const { return viscosityFreeStreamND; }

  /*!
   * \brief Get the value of the non-dimensionalized freestream thermal conductivity.
   * \return Non-dimensionalized freestream thermal conductivity.
   */
  su2double GetThermalConductivityFreeStreamND(void) const { return thermalConductivityFreeStreamND; }

  /*!
   * \brief Get the value of the non-dimensionalized freestream heat capacity at constant pressure.
   * \return Non-dimensionalized freestream heat capacity at constant pressure.
   */
  su2double GetSpecificHeatCpFreeStreamND(void) const { return specificHeatCpFreeStreamND; }

  /*!
   * \brief Get the value of the non-dimensionalized freestream viscosity.
   * \return Non-dimensionalized freestream viscosity.
   */
  su2double GetTkeFreeStreamND(void) const { return tkeFreeStreamND; }

  /*!
   * \brief Get the value of the non-dimensionalized freestream viscosity.
   * \return Non-dimensionalized freestream viscosity.
   */
  su2double GetOmegaFreeStreamND(void) const { return omegaFreeStreamND; }

  /*!
   * \brief Get the value of the non-dimensionalized freestream viscosity.
   * \return Non-dimensionalized freestream viscosity.
   */
  su2double GetTkeFreeStream(void) const { return tkeFreeStream; }

  /*!
   * \brief Get the value of the non-dimensionalized freestream viscosity.
   * \return Non-dimensionalized freestream viscosity.
   */
  su2double GetOmegaFreeStream(void) const { return omegaFreeStream; }

  /*!
   * \brief Get the value of the non-dimensionalized freestream intermittency.
   * \return Non-dimensionalized freestream intermittency.
   */
  su2double GetIntermittencyFreeStream(void) const { return intermittencyFreeStream; }

  /*!
   * \brief Get the value of the freestream momentum thickness Reynolds number.
   * \return Freestream momentum thickness Reynolds number.
   */
  su2double GetReThetaTFreeStream() const { return reThetaTFreeStream; }

  /*!
   * \brief Get the value of the non-dimensionalized freestream turbulence intensity.
   * \return Non-dimensionalized freestream intensity.
   */
  su2double GetTurbulenceIntensityFreeStream(void) const { return turbIntensityAndViscRatioFreeStream[0]; }

  /*!
   * \brief Get the value of the non-dimensionalized freestream turbulence intensity.
   * \return Non-dimensionalized freestream intensity.
   */
  su2double GetNuFactorFreeStream(void) const { return nuFactorFreeStream; }

  /*!
   * \brief Get the k constant factor define a lower limit by multiplication with values in SST turbulence model.
   * \return Non-dimensionalized freestream intensity.
   */
  su2double GetKFactorLowerLimit(void) const { return kFactorLowerLimit; }

  /*!
   * \brief Get the w constant factor define a lower limit by multiplication with values in SST turbulencemodel.
   * \return Non-dimensionalized freestream intensity.
   */
  su2double GetOmegaFactorLowerLimit(void) const { return omegaFactorLowerLimit; }

  /*!
   * \brief Get the value of the non-dimensionalized engine turbulence intensity.
   * \return Non-dimensionalized engine intensity.
   */
  su2double GetNuFactorEngine(void) const { return nuFactorEngine; }

  /*!
   * \brief Get the flag to use exhaust mass flow as inlet mass flow.
   * \return TRUE if exhaust mass flow is used as inlet mass flow.
   */
  bool GetExhaustToInletEngine(void) const { return out2inMdotEngine; }

  /*!
   * \brief Get the value of the non-dimensionalized actuator disk turbulence intensity.
   * \return Non-dimensionalized actuator disk intensity.
   */
  su2double GetSecondaryFlowActDisk(void) const { return secondaryFlowActDisk; }

  /*!
   * \brief Get the value of the non-dimensionalized actuator disk turbulence intensity.
   * \return Non-dimensionalized actuator disk intensity.
   */
  su2double GetInitialBCThrust(void) const { return initialBCThrust; }

  /*!
   * \brief Get the value of the non-dimensionalized actuator disk turbulence intensity.
   * \return Non-dimensionalized actuator disk intensity.
   */
  void SetInitialBCThrust(su2double bcthrust) { initialBCThrust = bcthrust; }

  /*!
   * \brief Get the value of the turbulent to laminar viscosity ratio.
   * \return Ratio of turbulent to laminar viscosity ratio.
   */
  su2double GetTurb2LamViscRatioFreeStream(void) const { return turbIntensityAndViscRatioFreeStream[1]; }

  /*!
   * \brief Get the value of the Reynolds length.
   * \return Reynolds length.
   */
  su2double GetLengthReynolds(void) const { return lengthReynolds; }

  /*!
   * \brief Get the reference area for non dimensional coefficient computation. If the value from the
   *        is 0 then, the code will compute the reference area using the projection of the shape into
   *        the z plane (3D) or the x plane (2D).
   * \return Value of the reference area for coefficient computation.
   */
  su2double GetRefArea(void) const { return refArea; }

  /*!
   * \brief Get the thermal expansion coefficient.
   * \return Value of the thermal expansion coefficient.
   */
  su2double GetThermalExpansionCoeff(void) const { return thermalExpansionCoeff; }

  /*!
   * \brief Get the non-dim. thermal expansion coefficient.
   * \return Value of the non-dim. thermal expansion coefficient.
   */
  su2double GetThermalExpansionCoeffND(void) const { return thermalExpansionCoeffND; }

  /*!
   * \brief Set the thermal expansion coefficient.
   * \param[in] thermalExpansion - thermal expansion coefficient
   */
  void SetThermalExpansionCoeff(su2double thermalExpansion) { thermalExpansionCoeff = thermalExpansion; }

  /*!
   * \brief Set the non-dim. thermal expansion coefficient.
   * \param[in] val_thermal_expansion - non-dim. thermal expansion coefficient
   */
  void SetThermalExpansionCoeffND(su2double thermalExpansionnd) { thermalExpansionCoeffND = thermalExpansionnd; }

  /*!
   * \brief Get the value of the reference density for custom incompressible non-dimensionalization.
   * \return Reference density for custom incompressible non-dimensionalization.
   */
  su2double GetIncDensityRef(void) const { return incDensityRef; }

  /*!
   * \brief Get the value of the reference velocity for custom incompressible non-dimensionalization.
   * \return Reference velocity for custom incompressible non-dimensionalization.
   */
  su2double GetIncVelocityRef(void) const { return incVelocityRef; }

  /*!
   * \brief Get the value of the reference temperature for custom incompressible non-dimensionalization.
   * \return Reference temperature for custom incompressible non-dimensionalization.
   */
  su2double GetIncTemperatureRef(void) const { return incTemperatureRef; }

  /*!
   * \brief Get the value of the initial density for incompressible flows.
   * \return Initial density for incompressible flows.
   */
  su2double GetIncDensityInit(void) const { return incDensityInit; }

  /*!
   * \brief Get the value of the initial velocity for incompressible flows.
   * \return Initial velocity for incompressible flows.
   */
  const su2double* GetIncVelocityInit(void) const { return velInit; }

  /*!
   * \brief Get the value of the initial temperature for incompressible flows.
   * \return Initial temperature for incompressible flows.
   */
  su2double GetIncTemperatureInit(void) const { return incTemperatureInit; }

  /*!
   * \brief Get Temperature limits for incompressible flows.
   * \return Temperature limits minimum and maximum values.
   */
  su2double GetTemperatureLimits(int iVar) const { return temperatureLimits[iVar]; }

  /*!
   * \brief Get the flag for activating species transport clipping.
   * \return Flag for species clipping.
   */
  bool GetSpeciesClipping() const { return speciesClipping; }

  /*!
   * \brief Get the maximum bound for scalar transport clipping
   * \return Maximum value for scalar clipping
   */
  su2double GetSpeciesClippingMax(unsigned short iVar) const { return speciesClippingMax[iVar]; }

  /*!
   * \brief Get the minimum bound for scalar transport clipping
   * \return Minimum value for scalar clipping
   */
  su2double GetSpeciesClippingMin(unsigned short iVar) const { return speciesClippingMin[iVar]; }

  /*!
   * \brief Get initial species value/concentration in the range [0,1].
   * \return Initial species value/concentration
   */
  const su2double* GetSpeciesInit() const { return speciesInit; }

  /*!
   * \brief Get the flag for using strong BC's for in- and outlets in the species solver.
   * \return Flag for strong BC's.
   */
  bool GetSpeciesStrongBC() const { return speciesStrongBC; }

  /*!
   * \brief Get the Young's modulus of elasticity.
   * \return Value of the Young's modulus of elasticity.
   */
  su2double GetElasticyMod(unsigned short idVal) const { return elasticityMod[idVal]; }

  /*!
   * \brief Decide whether to apply DE effects to the model.
   * \return <code>TRUE</code> if the DE effects are to be applied, <code>FALSE</code> otherwise.
   */
  bool GetDEEffects(void) const { return deEffects; }

  /*!
   * \brief Get the number of different electric constants.
   * \return Value of the DE modulus.
   */
  unsigned short GetnElectricConstant(void) const { return nElectricConstant; }

  /*!
   * \brief Get the value of the DE modulus.
   * \return Value of the DE modulus.
   */
  su2double GetElectricConstant(unsigned short iVar) const { return electricConstant[iVar]; }

  /*!
   * \brief Get the value of the B constant in the Knowles material model.
   * \return Value of the B constant in the Knowles material model.
   */
  su2double GetKnowlesB(void) const { return knowlesB; }

  /*!
   * \brief Get the value of the N constant in the Knowles material model.
   * \return Value of the N constant in the Knowles material model.
   */
  su2double GetKnowlesN(void) const { return knowlesN; }

  /*!
   * \brief Get the kind of design variable for FEA.
   * \return Value of the DE voltage.
   */
  unsigned short GetDVFEA(void) const { return kindDVFEA; }

  /*!
   * \brief Get the ID of the reference node.
   * \return Number of FSI subiters.
   */
  unsigned long GetRefNodeID(void) const { return refNodeID; }

  /*!
   * \brief Get the values for the reference node displacement.
   * \param[in] coeff - Index of the displacement.
   */
  su2double GetRefNodeDisplacement(unsigned short coeff) const { return refNodeDisplacement[coeff]; }

  /*!
   * \brief Get the penalty weight value for the objective function.
   * \return  Penalty weight value for the reference geometry objective function.
   */
  su2double GetRefNodePenalty(void) const { return refNodePenalty; }

  /*!
   * \brief Decide whether it's necessary to read a reference geometry.
   */
  bool GetRefGeom(void) const { return refGeom; }

  /*!
   * \brief Consider only the surface of the reference geometry.
   */
  bool GetRefGeomSurf(void) const { return refGeomSurf; }

  /*!
   * \brief Get the name of the file with the reference geometry of the structural problem.
   * \return Name of the file with the reference geometry of the structural problem.
   */
  string GetRefGeomFEMFileName(void) const { return refGeomFEMFileName; }

  /*!
   * \brief Get the format of the reference geometry file.
   * \return Format of the reference geometry file.
   */
  unsigned short GetRefGeomFileFormat(void) const { return refGeomFileFormat; }

  /*!
   * \brief Formulation for 2D elasticity (plane stress - strain)
   * \return Flag to 2D elasticity model.
   */
  Struct2dform GetElas2DFormulation() const { return kind2DElasForm; }

  /*!
   * \brief Decide whether it's necessary to read a reference geometry.
   * \return <code>TRUE</code> if it's necessary to read a reference geometry, <code>FALSE</code> otherwise.
   */
  bool GetPrestretch(void) const { return prestretch; }

  /*!
   * \brief Get the name of the file with the element properties for structural problems.
   * \return Name of the file with the element properties of the structural problem.
   */
  string GetFEAFileName(void) const {
    string feaFilename = feaFileName;

    /*--- strip the extension if it is present, only if it is .dat ---*/
    PrintingToolbox::TrimExtension(".dat", feaFilename);

    /*--- If multizone, append zone name ---*/
    if (multizoneProblem) feaFilename = GetMultizoneFileName(feaFilename, GetiZone(), "");

    /*--- Add the extension again ---*/
    feaFilename += ".dat";

    /*--- return the stripped filename base, without extension. ---*/
    return feaFilename;
  }

  /*!
   * \brief Determine if advanced features are used from the element-based FEA analysis (experimental feature).
   * \return <code>TRUE</code> is experimental, <code>FALSE</code> is the default behaviour.
   */
  inline bool GetAdvancedFEAElementBased(void) const { return feaAdvancedMode; }

  /*!
   * \brief Get the name of the file with the reference geometry of the structural problem.
   * \return Name of the file with the reference geometry of the structural problem.
   */
  string GetPrestretchFEMFileName(void) const { return prestretchFEMFileName; }

  /*!
   * \brief Get the Poisson's ratio.
   * \return Value of the Poisson's ratio.
   */
  su2double GetPoissonRatio(unsigned short idVal) const { return poissonRatio[idVal]; }

  /*!
   * \brief Get the Material Density.
   * \return Value of the Material Density.
   */
  su2double GetMaterialDensity(unsigned short idVal) const { return materialDensity[idVal]; }

  /*!
   * \brief Get the thermal expansion coefficient.
   */
  su2double GetMaterialThermalExpansion(unsigned short idVal) const { return materialThermalExpansion[idVal]; }

  /*!
   * \brief Temperature at which there is no stress from thermal expansion.
   */
  su2double GetMaterialReferenceTemperature() const { return materialReferenceTemperature; }

  /*!
   * \brief Compressibility/incompressibility of the solids analysed using the structural solver.
   * \return Compressible or incompressible.
   */
  StructCompress GetMaterialCompressibility(void) const { return kindMaterialCompress; }

  /*!
   * \brief Compressibility/incompressibility of the solids analysed using the structural solver.
   * \return Compressible or incompressible.
   */
  StructModel GetMaterialModel(void) const { return kindMaterial; }

  /*!
   * \brief Geometric conditions for the structural solver.
   * \return Small or large deformation structural analysis.
   */
  StructDeformation GetGeometricConditions(void) const { return kindStructSolver; }

  /*!
   * \brief Get the reference length for computing moment (the default value is 1).
   * \return Reference length for moment computation.
   */
  su2double GetRefLength(void) const { return refLength; }

  /*!
   * \brief Get the reference element length for computing the slope limiting epsilon.
   * \return Reference element length for slope limiting epsilon.
   */
  su2double GetRefElemLength(void) const { return refElemLength; }

  /*!
   * \brief Get the reference coefficient for detecting sharp edges.
   * \return Reference coefficient for detecting sharp edges.
   */
  su2double GetRefSharpEdges(void) const { return refSharpEdges; }

  /*!
   * \brief Get the volume of the whole domain using the fine grid, this value is common for all the grids
   *        in the multigrid method.
   * \return Volume of the whole domain.
   */
  su2double GetDomainVolume(void) const { return domainVolume; }

  /*!
   * \brief In case the <i>RefArea</i> is equal to 0 then, it is necessary to compute a reference area,
   *        with this function we set the value of the reference area.
   * \param[in] area - Value of the reference area for non dimensional coefficient computation.
   */
  void SetRefArea(su2double area) { refArea = area; }

  /*!
   * \brief In case the <i>SemiSpan</i> is equal to 0 then, it is necessary to compute the max y distance,
   *        with this function we set the value of the semi span.
   * \param[in] semispan - Value of the semispan.
   */
  void SetSemiSpan(su2double semispan) { semiSpan = semispan; }

  /*!
   * \brief Set the value of the domain volume computed on the finest grid.
   * \note This volume do not include the volume of the body that is being simulated.
   * \param[in] volume - Value of the domain volume computed on the finest grid.
   */
  void SetDomainVolume(su2double volume) { domainVolume = volume; }

  /*!
   * \brief Set the finest mesh in a multigrid strategy.
   * \note If we are using a Full Multigrid Strategy or a start up with finest grid, it is necessary
   *       to change several times the finest grid.
   * \param[in] finestmesh - Index of the finest grid.
   */
  void SetFinestMesh(unsigned short finestmesh) { finestMesh = finestmesh; }

  /*!
   * \brief Set the kind of time integration scheme.
   * \note If we are solving different equations it will be necessary to change several
   *       times the kind of time integration, to choose the right scheme.
   * \param[in] kindTimeintscheme - Kind of time integration scheme.
   */
  void SetKindTimeIntScheme(unsigned short kindTimeintscheme) { kindTimeNumScheme = kindTimeintscheme; }

  /*!
   * \brief Set the parameters of the convective numerical scheme.
   * \note The parameters will change because we are solving different kind of equations.
   * \param[in] kindConvnumscheme - Center or upwind scheme.
   * \param[in] valKindCentered - If centered scheme, kind of centered scheme (JST, etc.).
   * \param[in] valKindUpwind - If upwind scheme, kind of upwind scheme (Roe, etc.).
   * \param[in] kindSlopelimit - If upwind scheme, kind of slope limit.
   * \param[in] valMuscl - Define if we apply a MUSCL scheme or not.
   * \param[in] valMusclKappa - Define the blending coefficient for the MUSCL scheme.
   * \param[in] kindFem - If FEM, what kind of FEM discretization.
   */
  void SetKindConvNumScheme(unsigned short kindConvnumscheme, CENTERED valKindCentered, UPWIND valKindUpwind,
                            LIMITER kindSlopelimit, bool valMuscl, su2double valMusclKappa, unsigned short kindFem);

  /*!
   * \brief Get the value of limiter coefficient.
   * \return Value of the limiter coefficient.
   */
  su2double GetVenkatLimiterCoeff(void) const { return venkatLimiterCoeff; }

  /*!
   * \brief Freeze the value of the limiter after a number of iterations.
   * \return Number of iterations.
   */
  unsigned long GetLimiterIter(void) const { return limiterIter; }

  /*!
   * \brief Get the value of sharp edge limiter.
   * \return Value of the sharp edge limiter coefficient.
   */
  su2double GetAdjSharpLimiterCoeff(void) const { return adjSharpLimiterCoeff; }

  /*!
   * \brief Get the Reynolds number. Dimensionless number that gives a measure of the ratio of inertial forces
   *        to viscous forces and consequently quantifies the relative importance of these two types of forces
   *        for given flow condition.
   * \return Value of the Reynolds number.
   */
  su2double GetReynolds(void) const { return reynolds; }

  /*!
   * \brief Get the Froude number for free surface problems.
   * \return Value of the Froude number.
   */
  su2double GetFroude(void) const { return froude; }

  /*!
   * \brief Set the Froude number for free surface problems.
   * \param[in] valFroude - Value of the Froude number.
   */
  void SetFroude(su2double valFroude) { froude = valFroude; }

  /*!
   * \brief Set the Mach number.
   * \param[in] valMach - Value of the Mach number.
   */
  void SetMach(su2double valMach) { mach = valMach; }

  /*!
   * \brief Set the Reynolds number.
   * \param[in] valReynolds - Value of the Reynolds number.
   */
  void SetReynolds(su2double valReynolds) { reynolds = valReynolds; }

  /*!
   * \brief Set the reference length for nondimensionalization.
   * \param[in] valLengthRef - Value of the reference length.
   */
  void SetLengthRef(su2double valLengthRef) { lengthRef = valLengthRef; }

  /*!
   * \brief Set the reference velocity for nondimensionalization.
   * \param[in] valVelocityRef - Value of the reference velocity.
   */
  void SetVelocityRef(su2double valVelocityRef) { velocityRef = valVelocityRef; }

  /*!
   * \brief Set the reference pressure for nondimensionalization.
   * \param[in] valPressureRef - Value of the reference pressure.
   */
  void SetPressureRef(su2double valPressureRef) { pressureRef = valPressureRef; }

  /*!
   * \brief Set the reference pressure for nondimensionalization.
   * \param[in] valDensityRef - Value of the reference pressure.
   */
  void SetDensityRef(su2double valDensityRef) { densityRef = valDensityRef; }

  /*!
   * \brief Set the reference temperature for nondimensionalization.
   * \param[in] valTemperatureRef - Value of the reference temperature.
   */
  void SetTemperatureRef(su2double valTemperatureRef) { temperatureRef = valTemperatureRef; }

  /*!
   * \brief Set the reference temperature.
   * \param[in] valTemperatureVeRef - Value of the reference temperature.
   */
  void SetTemperatureVeRef(su2double valTemperatureVeRef) { temperatureVeRef = valTemperatureVeRef; }

  /*!
   * \brief Set the reference time for nondimensionalization.
   * \param[in] valTimeRef - Value of the reference time.
   */
  void SetTimeRef(su2double valTimeRef) { timeRef = valTimeRef; }

  /*!
   * \brief Set the reference energy for nondimensionalization.
   * \param[in] valEnergyRef - Value of the reference energy.
   */
  void SetEnergyRef(su2double valEnergyRef) { energyRef = valEnergyRef; }

  /*!
   * \brief Set the reference Omega for nondimensionalization.
   * \param[in] valOmegaRef - Value of the reference omega.
   */
  void SetOmegaRef(su2double valOmegaRef) { omegaRef = valOmegaRef; }

  /*!
   * \brief Set the reference Force for nondimensionalization.
   * \param[in] valForceRef - Value of the reference Force.
   */
  void SetForceRef(su2double valForceRef) { forceRef = valForceRef; }

  /*!
   * \brief Set the reference gas-constant for nondimensionalization.
   * \param[in] valGasConstantRef - Value of the reference gas-constant.
   */
  void SetGasConstantRef(su2double valGasConstantRef) { gasConstantRef = valGasConstantRef; }

  /*!
   * \brief Set the gas-constant.
   * \param[in] valGasConstant - Value of the gas-constant.
   */
  void SetGasConstant(su2double valGasConstant) { gasConstant = valGasConstant; }

  /*!
   * \brief Set the heat flux reference value.
   * \return Value of the reference heat flux.
   */
  void SetHeatFluxRef(su2double valHeatFluxRef) { heatFluxRef = valHeatFluxRef; }

  /*!
   * \brief Set the reference viscosity for nondimensionalization.
   * \param[in] valViscosityRef - Value of the reference viscosity.
   */
  void SetViscosityRef(su2double valViscosityRef) { viscosityRef = valViscosityRef; }

  /*!
   * \brief Set the reference conductivity for nondimensionalization.
   * \param[in] conductivityRef - Value of the reference conductivity.
   */
  void SetConductivityRef(su2double conductivityRef) { thermalConductivityRef = conductivityRef; }

  /*!
   * \brief Set the nondimensionalized freestream pressure.
   * \param[in] pressureFreestreamnd - Value of the nondimensionalized freestream pressure.
   */
  void SetPressureFreeStreamND(su2double pressureFreestreamnd) { pressureFreeStreamND = pressureFreestreamnd; }

  /*!
   * \brief Set the freestream pressure.
   * \param[in] pressureFreestream - Value of the freestream pressure.
   */
  void SetPressureFreeStream(su2double pressureFreestream) { pressureFreeStream = pressureFreestream; }

  /*!
   * \brief Set the non-dimensionalized thermodynamic pressure for low Mach problems.
   * \return Value of the non-dimensionalized thermodynamic pressure.
   */
  void SetPressureThermodynamicND(su2double pressureThermodynamicnd) {
    pressureThermodynamicND = pressureThermodynamicnd;
  }

  /*!
   * \brief Set the thermodynamic pressure for low Mach problems.
   * \return Value of the thermodynamic pressure.
   */
  void SetPressureThermodynamic(su2double valPressureThermodynamic) {
    pressureThermodynamic = valPressureThermodynamic;
  }

  /*!
   * \brief Set the nondimensionalized freestream density.
   * \param[in] densityFreestreamnd - Value of the nondimensionalized freestream density.
   */
  void SetDensityFreeStreamND(su2double densityFreestreamnd) { densityFreeStreamND = densityFreestreamnd; }

  /*!
   * \brief Set the freestream density.
   * \param[in] densityFreestream - Value of the freestream density.
   */
  void SetDensityFreeStream(su2double densityFreestream) { densityFreeStream = densityFreestream; }

  /*!
   * \brief Set the freestream viscosity.
   * \param[in] viscosityFreestream - Value of the freestream viscosity.
   */
  void SetViscosityFreeStream(su2double viscosityFreestream) { viscosityFreeStream = viscosityFreestream; }

  /*!
   * \brief Set the freestream thermal conductivity.
   * \param[in] thermalconductivityFreestream - Value of the freestream thermal conductivity.
   */
  void SetThermalConductivityFreeStream(su2double thermalconductivityFreestream) {
    thermalConductivityFreeStream = thermalconductivityFreestream;
  }

  /*!
   * \brief Set the freestream specific heat capacity at constant pressure.
   * \param[in] specificheatCpFreestream - Value of the freestream specific heat capacity at constant pressure.
   */
  void SetSpecificHeatCpFreeStream(su2double specificheatCpFreestream) {
    specificHeatCpFreeStream = specificheatCpFreestream;
  }

  /*!
   * \brief Set the magnitude of the free-stream velocity.
   * \param[in] modvelFreestream - Magnitude of the free-stream velocity.
   */
  void SetModVelFreeStream(su2double modvelFreestream) { modVelFreeStream = modvelFreestream; }

  /*!
   * \brief Set the non-dimensional magnitude of the free-stream velocity.
   * \param[in] modvelFreestreamnd - Non-dimensional magnitude of the free-stream velocity.
   */
  void SetModVelFreeStreamND(su2double modvelFreestreamnd) { modVelFreeStreamND = modvelFreestreamnd; }

  /*!
   * \brief Set the freestream temperature.
   * \param[in] temperatureFreestream - Value of the freestream temperature.
   */
  void SetTemperatureFreeStream(su2double temperatureFreestream) { temperatureFreeStream = temperatureFreestream; }

  /*!
   * \brief Set the non-dimensional freestream temperature.
   * \param[in] temperatureFreestreamnd - Value of the non-dimensional freestream temperature.
   */
  void SetTemperatureFreeStreamND(su2double temperatureFreestreamnd) {
    temperatureFreeStreamND = temperatureFreestreamnd;
  }

  /*!
   * \brief Set the freestream vibrational-electronic temperature.
   * \param[in] temperatureVeFreestream - Value of the freestream vibrational-electronic temperature.
   */
  void SetTemperatureVeFreeStream(su2double temperatureVeFreestream) {
    temperatureVeFreeStream = temperatureVeFreestream;
  }

  /*!
   * \brief Set the non-dimensional freestream vibrational-electronic temperature.
   * \param[in] temperatureVeFreestreamnd - Value of the non-dimensional freestream vibrational-electronic temperature.
   */
  void SetTemperatureVeFreeStreamND(su2double temperatureVeFreestreamnd) {
    temperatureVeFreeStreamND = temperatureVeFreestreamnd;
  }

  /*!
   * \brief Set the non-dimensional gas-constant.
   * \param[in] gasConstantnd - Value of the non-dimensional gas-constant.
   */
  void SetGasConstantND(su2double gasConstantnd) { gasConstantND = gasConstantnd; }

  /*!
   * \brief Set the free-stream velocity.
   * \param[in] velocityFreestream - Value of the free-stream velocity component.
   * \param[in] dim - Value of the current dimension.
   */
  void SetVelocityFreeStream(su2double velocityFreestream, unsigned short dim) { velInf[dim] = velocityFreestream; }

  /*!
   * \brief Set the non-dimensional free-stream velocity.
   * \param[in] velocityFreestreamnd - Value of the non-dimensional free-stream velocity component.
   * \param[in] dim - Value of the current dimension.
   */
  void SetVelocityFreeStreamND(su2double velocityFreestreamnd, unsigned short dim) {
    velocityFreeStreamND[dim] = velocityFreestreamnd;
  }

  /*!
   * \brief Set the non-dimensional free-stream viscosity.
   * \param[in] viscosityFreestreamnd - Value of the non-dimensional free-stream viscosity.
   */
  void SetViscosityFreeStreamND(su2double viscosityFreestreamnd) { viscosityFreeStreamND = viscosityFreestreamnd; }

  /*!
   * \brief Set the non-dimensional free-stream thermal conductivity.
   * \param[in] thermalconductivityFreestreamnd - Value of the non-dimensional free-stream thermal conductivity.
   */
  void SetThermalConductivityFreeStreamND(su2double thermalconductivityFreestreamnd) {
    thermalConductivityFreeStreamND = thermalconductivityFreestreamnd;
  }

  /*!
   * \brief Set the non-dimensional free-stream specific heat capacity at constant pressure.
   * \param[in] specificheatCpFreestreamnd - Value of the non-dimensional free-stream specific heat capacity at constant
   * pressure.
   */
  void SetSpecificHeatCpFreeStreamND(su2double specificheatCpFreestreamnd) {
    specificHeatCpFreeStreamND = specificheatCpFreestreamnd;
  }

  /*!
   * \brief Set the non-dimensional freestream turbulent kinetic energy.
   * \param[in] tkeFreestreamnd - Value of the non-dimensional freestream turbulent kinetic energy.
   */
  void SetTkeFreeStreamND(su2double tkeFreestreamnd) { tkeFreeStreamND = tkeFreestreamnd; }

  /*!
   * \brief Set the non-dimensional freestream specific dissipation rate omega.
   * \param[in] omegaFreestreamnd - Value of the non-dimensional freestream specific dissipation rate omega.
   */
  void SetOmegaFreeStreamND(su2double omegaFreestreamnd) { omegaFreeStreamND = omegaFreestreamnd; }

  /*!
   * \brief Set the freestream turbulent kinetic energy.
   * \param[in] tkeFreestream - Value of the freestream turbulent kinetic energy.
   */
  void SetTkeFreeStream(su2double tkeFreestream) { tkeFreeStream = tkeFreestream; }

  /*!
   * \brief Set the freestream specific dissipation rate omega.
   * \param[in] omegaFreestream - Value of the freestream specific dissipation rate omega.
   */
  void SetOmegaFreeStream(su2double omegaFreestream) { omegaFreeStream = omegaFreestream; }

  /*!
   * \brief Set the freestream momentum thickness Reynolds number.
   * \param[in] reThetaTFreestream - Value of the freestream momentum thickness Reynolds number.
   */
  void SetReThetaTFreeStream(su2double reThetaTFreestream) { reThetaTFreeStream = reThetaTFreestream; }

  /*!
   * \brief Set the non-dimensional freestream energy.
   * \param[in] energyFreestreamnd - Value of the non-dimensional freestream energy.
   */
  void SetEnergyFreeStreamND(su2double energyFreestreamnd) { energyFreeStreamND = energyFreestreamnd; }

  /*!
   * \brief Set the freestream energy.
   * \param[in] energyFreestream - Value of the freestream energy.
   */
  void SetEnergyFreeStream(su2double energyFreestream) { energyFreeStream = energyFreestream; }

  /*!
   * \brief Set the thermal diffusivity for solids.
   * \param[in] valThermalDiffusivity - Value of the thermal diffusivity.
   */
  void SetThermalDiffusivity(su2double valThermalDiffusivity) { thermalDiffusivity = valThermalDiffusivity; }

  /*!
   * \brief Set the non-dimensional total time for unsteady simulations.
   * \param[in] totalUnsttimend - Value of the non-dimensional total time.
   */
  void SetTotalUnstTimeND(su2double totalUnsttimend) { totalUnstTimeND = totalUnsttimend; }

  /*!
   * \brief Get the angle of attack of the body. This is the angle between a reference line on a lifting body
   *        (often the chord line of an airfoil) and the vector representing the relative motion between the
   *        lifting body and the fluid through which it is moving.
   * \return Value of the angle of attack.
   */
  su2double GetAoA(void) const { return aoA; }

  /*!
   * \brief Get the off set angle of attack of the body. The solution and the geometry
   *        file are able to modifity the angle of attack in the config file
   * \return Value of the off set angle of attack.
   */
  su2double GetAoAOffset(void) const { return aoAOffset; }

  /*!
   * \brief Get the off set sideslip angle of the body. The solution and the geometry
   *        file are able to modifity the angle of attack in the config file
   * \return Value of the off set sideslip angle.
   */
  su2double GetAoSOffset(void) const { return aoSOffset; }

  /*!
   * \brief Get the functional sensitivity with respect to changes in the angle of attack.
   * \return Value of the angle of attack.
   */
  su2double GetAoASens(void) const { return aoASens; }

  /*!
   * \brief Set the angle of attack.
   * \param[in] valAoA - Value of the angle of attack.
   */
  void SetAoA(su2double valAoA) { aoA = valAoA; }

  /*!
   * \brief Set the off set angle of attack.
   * \param[in] val_AoA - Value of the angle of attack.
   */
  void SetAoAOffset(su2double valAoAOffset) { aoAOffset = valAoAOffset; }

  /*!
   * \brief Set the off set sideslip angle.
   * \param[in] val_AoA - Value of the off set sideslip angle.
   */
  void SetAoSOffset(su2double valAoSOffset) { aoSOffset = valAoSOffset; }

  /*!
   * \brief Set the angle of attack.
   * \param[in] val_AoA - Value of the angle of attack.
   */
  void SetAoASens(su2double valAoASens) { aoASens = valAoASens; }

  /*!
   * \brief Set the angle of attack.
   * \param[in] val_AoA - Value of the angle of attack.
   */
  void SetAoS(su2double valAoS) { aoS = valAoS; }

  /*!
   * \brief Get the angle of sideslip of the body. It relates to the rotation of the aircraft centerline from
   *        the relative wind.
   * \return Value of the angle of sideslip.
   */
  su2double GetAoS(void) const { return aoS; }

  /*!
   * \brief Get the charge coefficient that is used in the poissonal potential simulation.
   * \return Value of the charge coefficient.
   */
  su2double GetChargeCoeff(void) const { return chargeCoeff; }

  /*!
   * \brief Get the number of multigrid levels.
   * \return Number of multigrid levels (without including the original grid).
   */
  unsigned short GetnMGLevels(void) const { return nMGLevels; }

  /*!
   * \brief Set the number of multigrid levels.
   * \param[in] nmgLevels - Index of the mesh were the CFL is applied
   */
  void SetMGLevels(unsigned short nmgLevels) {
    nMGLevels = nmgLevels;
    /*--- Clamp so FinestMesh can never point past the last level that still exists. ---*/
    if ((kindMGCycle == MgCycle::FULL) || (finestMesh > nmgLevels)) {
      SetFinestMesh(nmgLevels);
    }
  }

  /*!
   * \brief Get the index of the finest grid.
   * \return Index of the finest grid in a multigrid strategy, this is 0 unless we are
   performing a Full multigrid.
   */
  unsigned short GetFinestMesh(void) const { return finestMesh; }

  /*!
   * \brief Get the kind of multigrid (V, W or FULLMG).
   * \note This variable is used in a recursive way to perform the different kind of cycles
   * \return 0 or 1 depending of we are dealing with a V or W cycle.
   */
  MgCycle GetMGCycle(void) const { return kindMGCycle; }

  /*!
   * \brief Get the king of evaluation in the geometrical module.
   * \return 0 or 1 depending of we are dealing with a V or W cycle.
   */
  unsigned short GetGeometryMode(void) const { return geometryMode; }

  /*!
   * \brief Get the Courant Friedrich Levi number for each grid.
   * \param[in] mesh - Index of the mesh were the CFL is applied.
   * \return CFL number for each grid.
   */
  su2double GetCFL(unsigned short mesh) const { return cfl[mesh]; }

  /*!
   * \brief Get the Courant Friedrich Levi number for each grid.
   * \param[in] mesh - Index of the mesh were the CFL is applied.
   * \return CFL number for each grid.
   */
  void SetCFL(unsigned short mesh, su2double valCfl) { cfl[mesh] = valCfl; }

  /*!
   * \brief Get the Courant Friedrich Levi number for unsteady simulations.
   * \return CFL number for unsteady simulations.
   */
  su2double GetUnstCFL(void) const { return unstCFL; }

  /*!
   * \brief Get information about element reorientation
   * \return    <code>TRUE</code> means that elements can be reoriented if suspected unhealthy
   */
  bool GetReorientElements(void) const { return reorientElements; }

  /*!
   * \brief Get the Courant Friedrich Levi number for unsteady simulations.
   * \return CFL number for unsteady simulations.
   */
  su2double GetMaxDeltaTime(void) const { return maxDeltaTime; }

  /*!
   * \brief Get a parameter of the particular design variable.
   * \param[in] dv - Number of the design variable that we want to read.
   * \param[in] param - Index of the parameter that we want to read.
   * \return Design variable parameter.
   */
  su2double GetParamDV(unsigned short dv, unsigned short param) const { return paramDV[dv][param]; }

  /*!
   * \brief Get the coordinates of the FFD corner points.
   * \param[in] ffd - Index of the FFD box.
   * \param[in] val_coord - Index of the coordinate that we want to read.
   * \return Value of the coordinate.
   */
  su2double GetCoordFFDBox(unsigned short ffd, unsigned short index) const { return coordFFDBox[ffd][index]; }

  /*!
   * \brief Get the degree of the FFD corner points.
   * \param[in] ffd - Index of the FFD box.
   * \param[in] val_degree - Index (I,J,K) to obtain the degree.
   * \return Value of the degree in a particular direction.
   */
  unsigned short GetDegreeFFDBox(unsigned short ffd, unsigned short index) const { return degreeFFDBox[ffd][index]; }

  /*!
   * \brief Get the FFD Tag of a particular design variable.
   * \param[in] dv - Number of the design variable that we want to read.
   * \return Name of the FFD box.
   */
  string GetFFDTag(unsigned short dv) const { return ffdTag[dv]; }

  /*!
   * \brief Get the FFD Tag of a particular FFD box.
   * \param[in] ffd - Number of the FFD box that we want to read.
   * \return Name of the FFD box.
   */
  string GetTagFFDBox(unsigned short ffd) const { return tagFFDBox[ffd]; }

  /*!
   * \brief Get the number of design variables.
   * \return Number of the design variables.
   */
  unsigned short GetnDV(void) const { return nDV; }

  /*!
   * \brief Get the number of design variables.
   * \return Number of the design variables.
   */
  unsigned short GetnDVValue(unsigned short iDV) const {
    if (!nDVValue) return 0;
    return nDVValue[iDV];
  }

  /*!
   * \brief Get the total number of design variables.
   */
  unsigned short GetnDVTotal(void) const {
    if (!nDVValue) return 0;
    unsigned short sum = 0;
    for (unsigned short iDV = 0; iDV < nDV; iDV++) {
      sum += nDVValue[iDV];
    }
    return sum;
  }

  /*!
   * \brief Get the number of FFD boxes.
   * \return Number of FFD boxes.
   */
  unsigned short GetnFFDBox(void) const { return nFFDBox; }

  /*!
   * \brief Get the required continuity level at the surface intersection with the FFD
   * \return Continuity level at the surface intersection.
   */
  unsigned short GetFFDContinuity(void) const { return ffdContinuity; }

  /*!
   * \brief Get the coordinate system that we are going to use to define the FFD
   * \return Coordinate system (cartesian, spherical, etc).
   */
  unsigned short GetFFDCoordSystem(void) const { return ffdCoordSystem; }

  /*!
   * \brief Get the kind of FFD Blending function.
   * \return Kind of FFD Blending function.
   */
  unsigned short GetFFDBlending(void) const { return ffdBlending; }

  /*!
   * \brief Get the kind BSpline Order in i,j,k direction.
   * \return The kind BSpline Order in i,j,k direction.
   */
  const su2double* GetFFDBSplineOrder() const { return ffdCoeff; }

  /*!
   * \brief Get the number of Runge-Kutta steps.
   * \return Number of Runge-Kutta steps.
   */
  unsigned short GetnRKStep(void) const {
    unsigned short iRKLimit = 1;

    switch (GetKindTimeIntScheme()) {
      case RUNGE_KUTTA_EXPLICIT:
        iRKLimit = nRKStep;
        break;
      case CLASSICAL_RK4_EXPLICIT:
        iRKLimit = 4;
        break;
      case EULER_EXPLICIT:
      case EULER_IMPLICIT:
        iRKLimit = 1;
        break;
      default:
        iRKLimit = 1;
        break;
    }
    return iRKLimit;
  }

  /*!
   * \brief Get the number of time levels for time accurate local time stepping.
   * \return Number of time levels.
   */
  unsigned short GetnLevelsTimeAccurateLTS(void) const { return nLevelsTimeAccurateLTS; }

  /*!
   * \brief Set the number of time levels for time accurate local time stepping.
   * \param[in] nLevels - The number of time levels to be set.
   */
  void SetnLevelsTimeAccurateLTS(unsigned short nLevels) { nLevelsTimeAccurateLTS = nLevels; }

  /*!
   * \brief Get the number time DOFs for ADER-DG.
   * \return Number of time DOFs used in ADER-DG.
   */
  unsigned short GetnTimeDOFsADERDG(void) const { return nTimeDOFsADERDG; }

  /*!
   * \brief Get the location of the time DOFs for ADER-DG on the interval [-1..1].
   * \return The location of the time DOFs used in ADER-DG.
   */
  const su2double* GetTimeDOFsADERDG(void) const { return timeDOFsADERDG; }

  /*!
   * \brief Get the number time integration points for ADER-DG.
   * \return Number of time integration points used in ADER-DG.
   */
  unsigned short GetnTimeIntegrationADERDG(void) const { return nTimeIntegrationADERDG; }

  /*!
   * \brief Get the location of the time integration points for ADER-DG on the interval [-1..1].
   * \return The location of the time integration points used in ADER-DG.
   */
  const su2double* GetTimeIntegrationADERDG(void) const { return timeIntegrationADERDG; }

  /*!
   * \brief Get the weights of the time integration points for ADER-DG.
   * \return The weights of the time integration points used in ADER-DG.
   */
  const su2double* GetWeightsIntegrationADERDG(void) const { return weightsIntegrationADERDG; }

  /*!
   * \brief Get the total number of boundary markers of the local process including send/receive domains.
   * \return Total number of boundary markers.
   */
  unsigned short GetnMarkerAll(void) const { return nMarkerAll; }

  /*!
   * \brief Get the total number of boundary markers in the config file.
   * \return Total number of boundary markers.
   */
  unsigned short GetnMarkerCfgFile(void) const { return nMarkerCfgFile; }

  /*!
   * \brief Get the number of Euler boundary markers.
   * \return Number of Euler boundary markers.
   */
  unsigned short GetnMarkerEuler(void) const { return nMarkerEuler; }

  /*!
   * \brief Get the number of symmetry boundary markers.
   * \return Number of symmetry boundary markers.
   */
  unsigned short GetnMarkerSymWall(void) const { return nMarkerSymWall; }

  /*!
   * \brief Get the total number of boundary markers in the cfg plus the possible send/receive domains.
   * \return Total number of boundary markers.
   */
  unsigned short GetnMarkerMax(void) const { return nMarkerMax; }

  /*!
   * \brief Get the total number of boundary markers.
   * \return Total number of boundary markers.
   */
  unsigned short GetnMarkerEngineInflow(void) const { return nMarkerEngineInflow; }

  /*!
   * \brief Get the total number of boundary markers.
   * \return Total number of boundary markers.
   */
  unsigned short GetnMarkerEngineExhaust(void) const { return nMarkerEngineExhaust; }

  /*!
   * \brief Get the total number of boundary markers.
   * \return Total number of boundary markers.
   */
  unsigned short GetnMarkerNearFieldBound(void) const { return nMarkerNearFieldBound; }

  /*!
   * \brief Get the total number of deformable markers at the boundary.
   * \return Total number of deformable markers at the boundary.
   */
  unsigned short GetnMarkerDeformMesh(void) const { return nMarkerDeformMesh; }

  /*!
   * \brief Get the total number of markers in which the flow load is computed/employed.
   * \return Total number of markers in which the flow load is computed/employed.
   */
  unsigned short GetnMarkerFluidLoad(void) const { return nMarkerFluidLoad; }

  /*!
   * \brief Get the total number of boundary markers.
   * \return Total number of boundary markers.
   */
  unsigned short GetnMarkerFluidInterfaceBound(void) const { return nMarkerFluidInterfaceBound; }

  /*!
   * \brief Get the total number of boundary markers.
   * \return Total number of boundary markers.
   */
  unsigned short GetnMarkerActDiskInlet(void) const { return nMarkerActDiskInlet; }

  /*!
   * \brief Get the total number of boundary markers.
   * \return Total number of boundary markers.
   */
  unsigned short GetnMarkerActDiskOutlet(void) const { return nMarkerActDiskOutlet; }

  /*!
   * \brief Get the total number of boundary markers.
   * \return Total number of boundary markers.
   */
  unsigned short GetnMarkerOutlet(void) const { return nMarkerOutlet; }

  /*!
   * \brief Get the total number of monitoring markers.
   * \return Total number of monitoring markers.
   */
  unsigned short GetnMarkerMonitoring(void) const { return nMarkerMonitoring; }

  /*!
   * \brief Get the total number of DV markers.
   * \return Total number of DV markers.
   */
  unsigned short GetnMarkerDV(void) const { return nMarkerDV; }

  /*!
   * \brief Get the total number of moving markers.
   * \return Total number of moving markers.
   */
  unsigned short GetnMarkerMoving(void) const { return nMarkerMoving; }

  /*!
   * \brief Get the total number of markers for gradient treatment.
   * \return Total number of markers for gradient treatment.
   */
  unsigned short GetnMarkerSobolevBC(void) const { return nMarkerSobolevBC; }

  /*!
   * \brief Get the total number of Python customizable markers.
   * \return Total number of Python customizable markers.
   */
  unsigned short GetnMarkerPyCustom(void) const { return nMarkerPyCustom; }

  /*!
   * \brief Get the Python custom source term activation.
   * \return Custom source term is active or not.
   */
  bool GetPyCustomSource(void) const { return pyCustomSource; }

  /*!
   * \brief Get the total number of moving markers.
   * \return Total number of moving markers.
   */
  unsigned short GetnMarkerAnalyze(void) const { return nMarkerAnalyze; }

  /*!
   * \brief Get the total number of periodic markers.
   * \return Total number of periodic markers.
   */
  unsigned short GetnMarkerPeriodic(void) const { return nMarkerPerBound; }

  /*!
   * \brief Get the total (local) number of heat flux markers.
   * \return Total number of heat flux markers.
   */
  unsigned short GetnMarkerHeatFlux(void) const { return nMarkerHeatFlux; }

  /*!
   * \brief Get the total number of rough markers.
   * \return Total number of heat flux markers.
   */
  unsigned short GetnRoughWall(void) const { return nRoughWall; }

  /*!
   * \brief Get the total number of objectives in kind_objective list
   * \return Total number of objectives in kind_objective list
   */
  unsigned short GetnObj(void) const { return nObj; }

  /*!
   * \brief Stores the number of marker in the simulation.
   * \param[in] nmarker - Number of markers of the problem.
   */
  void SetnMarkerAll(unsigned short nmarker) { nMarkerAll = nmarker; }

  /*!
   * \brief Get the starting direct iteration number for the unsteady adjoint (reverse time integration).
   * \return Starting direct iteration number for the unsteady adjoint.
   */
  long GetUnstAdjointIter(void) const { return unstAdjointIter; }

  /*!
   * \brief Number of iterations to average (reverse time integration).
   * \return Starting direct iteration number for the unsteady adjoint.
   */
  unsigned long GetIterAvgObjective(void) const { return iterAvgObjective; }

  /*!
   * \brief Retrieves the number of periodic time instances for Harmonic Balance.
   * \return Number of periodic time instances for Harmonic Balance.
   */
  unsigned short GetnTimeInstances(void) const { return nTimeInstances; }

  /*!
   * \brief Retrieves the period of oscillations to be used with Harmonic Balance.
   * \return Period for Harmonic Balance.
   */
  su2double GetHarmonicBalancePeriod(void) const { return harmonicBalancePeriod; }

  /*!
   * \brief Set the current external iteration number.
   * \param[in] iter - Current external iteration number.
   */
  void SetExtIterOffSet(unsigned long iter) { extIterOffSet = iter; }

  /*!
   * \brief Set the current FSI iteration number.
   * \param[in] iter - Current FSI iteration number.
   */
  void SetOuterIter(unsigned long iter) { outerIter = iter; }

  /*!
   * \brief Set the current FSI iteration number.
   * \param[in] iter - Current FSI iteration number.
   */
  void SetInnerIter(unsigned long iter) { innerIter = iter; }

  /*!
   * \brief Set the current time iteration number.
   * \param[in] iter - Current FSI iteration number.
   */
  void SetTimeIter(unsigned long iter) { timeIter = iter; }

  /*!
   * \brief Get the current time iteration number.
   * \param[in] val_iter - Current time iterationnumber.
   */
  unsigned long GetTimeIter() const { return timeIter; }

  /*!
   * \brief Get the current internal iteration number.
   * \return Current external iteration.
   */
  unsigned long GetExtIterOffSet(void) const { return extIterOffSet; }

  /*!
   * \brief Get the current FSI iteration number.
   * \return Current FSI iteration.
   */
  unsigned long GetOuterIter(void) const { return outerIter; }

  /*!
   * \brief Get the current FSI iteration number.
   * \return Current FSI iteration.
   */
  unsigned long GetInnerIter(void) const { return innerIter; }

  /*!
   * \brief Get the iteration counter that times a spark ignition.
   * \return Outer iteration (multizone), time iteration (unsteady) or inner iteration.
   */
  unsigned long GetIgnitionIter() const { return multizoneProblem ? outerIter : (timeDomain ? timeIter : innerIter); }

  /*!
   * \brief Set the current physical time.
   * \param[in] t - Current physical time.
   */
  void SetPhysicalTime(su2double t) { physicalTime = t; }

  /*!
   * \brief Get the current physical time.
   * \return Current physical time.
   */
  su2double GetPhysicalTime(void) const { return physicalTime; }

  /*!
   * \brief Get information about writing the performance summary at the end of a calculation.
   * \return <code>TRUE</code> means that the performance summary will be written at the end of a calculation.
   */
  bool GetWrtPerformance(void) const { return wrtPerformance; }

  /*!
   * \brief Get information about the computational graph (e.g. memory usage) when using AD in reverse mode.
   * \return <code>TRUE</code> means that the tape statistics will be written after each recording.
   */
  bool GetWrtADStatistics(void) const { return wrtADStatistics; }

  /*!
   * \brief Get information about writing the mesh quality metrics to the visualization files.
   * \return <code>TRUE</code> means that the mesh quality metrics will be written to the visualization files.
   */
  bool GetWrtMeshQuality(void) const { return wrtMeshQuality; }

  /*!
   * \brief Write coarse grids to the visualization files.
   */
  bool GetWrtMultiGrid(void) const { return wrtMultiGrid; }

  /*!
   * \brief Get information about writing projected sensitivities on surfaces to an ASCII file with rows as x, y, z,
   * dJ/dx, dJ/dy, dJ/dz for each vertex. \return <code>TRUE</code> means that projected sensitivities on surfaces in an
   * ASCII file with rows as x, y, z, dJ/dx, dJ/dy, dJ/dz for each vertex will be written.
   */
  bool GetWrtProjectedSensitivity(void) const { return wrtProjectedSensitivity; }

  /*!
   * \brief Get information about the format for the input volume sensitvities.
   * \return Format of the input volume sensitivities.
   */
  unsigned short GetSensitivityFormat(void) const { return sensitivityFileFormat; }

  /*!
   * \brief Get information about writing sectional force files.
   * \return <code>TRUE</code> means that sectional force files will be written for specified markers.
   */
  bool GetPlotSectionForces(void) const { return plotSectionForces; }

  /*!
   * \brief Get the alpha (convective) coefficients for the Runge-Kutta integration scheme.
   * \param[in] step - Index of the step.
   * \return Alpha coefficient for the Runge-Kutta integration scheme.
   */
  su2double GetAlphaRKStep(unsigned short step) const { return rkAlphaStep[step]; }

  /*!
   * \brief Get the index of the surface defined in the geometry file.
   * \param[in] marker - Value of the marker in which we are interested.
   * \return Value of the index that is in the geometry file for the surface that
   *         has the marker <i>val_marker</i>.
   */
  string GetMarkerAllTagBound(unsigned short marker) const { return markerAllTagBound[marker]; }

  /*!
   * \brief Get the index of the surface defined in the geometry file.
   * \param[in] marker - Value of the marker in which we are interested.
   * \return Value of the index that is in the geometry file for the surface that
   *         has the marker <i>val_marker</i>.
   */
  string GetMarkerActDiskInletTagBound(unsigned short marker) const { return markerActDiskInlet[marker]; }

  /*!
   * \brief Get the index of the surface defined in the geometry file.
   * \param[in] marker - Value of the marker in which we are interested.
   * \return Value of the index that is in the geometry file for the surface that
   *         has the marker <i>val_marker</i>.
   */
  string GetMarkerActDiskOutletTagBound(unsigned short marker) const { return markerActDiskOutlet[marker]; }

  /*!
   * \brief Get the index of the surface defined in the geometry file.
   * \param[in] marker - Value of the marker in which we are interested.
   * \return Value of the index that is in the geometry file for the surface that
   *         has the marker <i>val_marker</i>.
   */
  string GetMarkerOutletTagBound(unsigned short marker) const { return markerOutlet[marker]; }

  /*!
   * \brief Get the index of the surface defined in the geometry file.
   * \param[in] marker - Value of the marker in which we are interested.
   * \return Value of the index that is in the geometry file for the surface that
   *         has the marker <i>val_marker</i>.
   */
  string GetMarkerEngineInflowTagBound(unsigned short marker) const { return markerEngineInflow[marker]; }

  /*!
   * \brief Get the index of the surface defined in the geometry file.
   * \param[in] marker - Value of the marker in which we are interested.
   * \return Value of the index that is in the geometry file for the surface that
   *         has the marker <i>val_marker</i>.
   */
  string GetMarkerEngineExhaustTagBound(unsigned short marker) const { return markerEngineExhaust[marker]; }

  /*!
   * \brief Get the name of the surface defined in the geometry file.
   * \param[in] marker - Value of the marker in which we are interested.
   * \return Name that is in the geometry file for the surface that
   *         has the marker <i>val_marker</i>.
   */
  string GetMarkerMonitoringTagBound(unsigned short marker) const { return markerMonitoring[marker]; }

  /*!
   * \brief Get the name of the surface defined in the geometry file.
   * \param[in] marker - Value of the marker in which we are interested.
   * \return Name that is in the geometry file for the surface that
   *         has the marker <i>val_marker</i>.
   */
  string GetMarkerHeatFluxTagBound(unsigned short marker) const { return markerHeatFlux[marker]; }

  /*!
   * \brief Get the list of markers for which to create copies.
   */
  std::vector<string> GetMarkerCreateCopy() const { return {markerCreateCopy, markerCreateCopy + nMarkerCreateCopy}; }

  /*!
   * \brief Get the tag if the iMarker defined in the geometry file.
   * \param[in] tag - Value of the tag in which we are interested.
   * \return Value of the marker <i>val_marker</i> that is in the geometry file
   *         for the surface that has the tag.
   */
  short GetMarkerAllTagBound(const string& tag) {
    for (unsigned short iMarker = 0; iMarker < nMarkerAll; iMarker++) {
      if (tag == markerAllTagBound[iMarker]) return iMarker;
    }
    return -1;
  }

  /*!
   * \brief Get the kind of boundary for each marker.
   * \param[in] marker - Index of the marker in which we are interested.
   * \return Kind of boundary for the marker <i>val_marker</i>.
   */
  unsigned short GetMarkerAllKindBC(unsigned short marker) const { return markerAllKindBC[marker]; }

  /*!
   * \brief Set the value of the boundary <i>val_boundary</i> (read from the config file)
   *        for the marker <i>val_marker</i>.
   * \param[in] marker - Index of the marker in which we are interested.
   * \param[in] boundary - Kind of boundary read from config file.
   */
  void SetMarkerAllKindBC(unsigned short marker, unsigned short boundary) { markerAllKindBC[marker] = boundary; }

  /*!
   * \brief Set the value of the index <i>val_index</i> (read from the geometry file) for
   *        the marker <i>val_marker</i>.
   * \param[in] marker - Index of the marker in which we are interested.
   * \param[in] index - Index of the surface read from geometry file.
   */
  void SetMarkerAllTagBound(unsigned short marker, string index) { markerAllTagBound[marker] = index; }

  /*!
   * \brief Set if a marker <i>val_marker</i> is going to be monitored <i>val_monitoring</i>
   *        (read from the config file).
   * \note This is important for non dimensional coefficient computation.
   * \param[in] marker - Index of the marker in which we are interested.
   * \param[in] monitoring - 0 or 1 depending if the the marker is going to be monitored.
   */
  void SetMarkerAllMonitoring(unsigned short marker, unsigned short monitoring) {
    markerAllMonitoring[marker] = monitoring;
  }

  /*!
   * \brief Set if a marker <i>val_marker</i> is going to be monitored <i>val_monitoring</i>
   *        (read from the config file).
   * \note This is important for non dimensional coefficient computation.
   * \param[in] marker - Index of the marker in which we are interested.
   * \param[in] val_monitoring - 0 or 1 depending if the the marker is going to be monitored.
   */
  void SetMarkerAllGeoEval(unsigned short marker, unsigned short geoeval) { markerAllGeoEval[marker] = geoeval; }

  /*!
   * \brief Set if a marker <i>val_marker</i> is going to be designed <i>val_designing</i>
   *        (read from the config file).
   * \note This is important for non dimensional coefficient computation.
   * \param[in] marker - Index of the marker in which we are interested.
   * \param[in] val_monitoring - 0 or 1 depending if the the marker is going to be designed.
   */
  void SetMarkerAllDesigning(unsigned short marker, unsigned short designing) {
    markerAllDesigning[marker] = designing;
  }

  /*!
   * \brief Set if a marker <i>val_marker</i> is going to be plot <i>val_plotting</i>
   *        (read from the config file).
   * \param[in] marker - Index of the marker in which we are interested.
   * \param[in] plotting - 0 or 1 depending if the the marker is going to be plot.
   */
  void SetMarkerAllPlotting(unsigned short marker, unsigned short plotting) { markerAllPlotting[marker] = plotting; }

  /*!
   * \brief Set if a marker <i>val_marker</i> is going to be plot <i>val_plotting</i>
   *        (read from the config file).
   * \param[in] marker - Index of the marker in which we are interested.
   * \param[in] val_plotting - 0 or 1 depending if the the marker is going to be plot.
   */
  void SetMarkerAllAnalyze(unsigned short marker, unsigned short analyze) { markerAllAnalyze[marker] = analyze; }

  /*!
   * \brief Set if a marker <i>val_marker</i> is part of the FSI interface <i>val_plotting</i>
   *        (read from the config file).
   * \param[in] marker - Index of the marker in which we are interested.
   * \param[in] val_plotting - 0 or 1 depending if the the marker is part of the FSI interface.
   */
  void SetMarkerAllZoneInterface(unsigned short marker, unsigned short fsiinterface) {
    markerAllZoneInterface[marker] = fsiinterface;
  }

  /*!
   * \brief Set if a marker <i>val_marker</i> is part of the Turbomachinery (read from the config file).
   * \param[in] marker - Index of the marker in which we are interested.
   * \param[in] val_turboperf - 0 if not part of Turbomachinery or greater than 1 if it is part.
   */
  void SetMarkerAllTurbomachinery(unsigned short marker, unsigned short turbo) {
    markerAllTurbomachinery[marker] = turbo;
  }

  /*!
   * \brief Set a flag to the marker <i>val_marker</i> part of the Turbomachinery (read from the config file).
   * \param[in] marker - Index of the marker in which we are interested.
   * \param[in] val_turboperflag - 0 if is not part of the Turbomachinery, flag INFLOW or OUTFLOW if it is part.
   */
  void SetMarkerAllTurbomachineryFlag(unsigned short marker, unsigned short turboflag) {
    markerAllTurbomachineryFlag[marker] = turboflag;
  }

  /*!
   * \brief Set if a marker <i>val_marker</i> is part of the MixingPlane interface (read from the config file).
   * \param[in] marker - Index of the marker in which we are interested.
   * \param[in] val_turboperf - 0 if not part of the MixingPlane interface or greater than 1 if it is part.
   */
  void SetMarkerAllMixingPlaneInterface(unsigned short marker, unsigned short mixplaInterface) {
    markerAllMixingPlaneInterface[marker] = mixplaInterface;
  }

  /*!
   * \brief Set if a marker <i>val_marker</i> is part of the Giles boundary (read from the config file).
   * \param[in] marker - Index of the marker in which we are interested.
   * \param[in] giles - 0 if not part of the Giles boundary or greater than 1 if it is part.
   */
  void SetMarkerAllGiles(unsigned short marker, unsigned short giles) { markerAllGiles[marker] = giles; }

  /*!
   * \brief Set if a marker <i>val_marker</i> is going to be affected by design variables <i>val_moving</i>
   *        (read from the config file).
   * \param[in] marker - Index of the marker in which we are interested.
   * \param[in] dv - 0 or 1 depending if the the marker is affected by design variables.
   */
  void SetMarkerAllDV(unsigned short marker, unsigned short dv) { markerAllDV[marker] = dv; }

  /*!
   * \brief Set if a marker <i>val_marker</i> is going to be moved <i>val_moving</i>
   *        (read from the config file).
   * \param[in] marker - Index of the marker in which we are interested.
   * \param[in] moving - 0 or 1 depending if the the marker is going to be moved.
   */
  void SetMarkerAllMoving(unsigned short marker, unsigned short moving) { markerAllMoving[marker] = moving; }

  /*!
   * \brief Set if a marker how <i>val_marker</i> is going to be applied in gradient treatment.
   * \param[in] marker - Index of the marker in which we are interested.
   * \param[in] sobolev - 0 or 1 depending if the marker is selected.
   */
  void SetMarkerAllSobolevBC(unsigned short marker, unsigned short sobolev) { markerAllSobolevBC[marker] = sobolev; }

  /*!
   * \brief Set if a marker <i>val_marker</i> allows deformation at the boundary.
   * \param[in] marker - Index of the marker in which we are interested.
   * \param[in] val_interface - 0 or 1 depending if the the marker is or not a DEFORM_MESH marker.
   */
  void SetMarkerAllDeformMesh(unsigned short marker, unsigned short deform) { markerAllDeformMesh[marker] = deform; }

  /*!
   * \brief Set if a marker <i>val_marker</i> allows deformation at the boundary.
   * \param[in] marker - Index of the marker in which we are interested.
   * \param[in] val_interface - 0 or 1 depending if the the marker is or not a DEFORM_MESH_SYM_PLANE marker.
   */
  void SetMarkerAllDeformMeshSymPlane(unsigned short marker, unsigned short deform) {
    markerAllDeformMeshSymPlane[marker] = deform;
  }

  /*!
   * \brief Set if a marker <i>val_marker</i> allows deformation at the boundary.
   * \param[in] marker - Index of the marker in which we are interested.
   * \param[in] val_interface - 0 or 1 depending if the the marker is or not a DEFORM_MESH_SYM_PLANE marker.
   */
  void SetMarkerAllDeformMeshInternal(unsigned short marker, unsigned short deform) {
    markerAllDeformMeshInternal[marker] = deform;
  }

  /*!
   * \brief Set if a in marker <i>val_marker</i> the flow load will be computed/employed.
   * \param[in] marker - Index of the marker in which we are interested.
   * \param[in] interface - 0 or 1 depending if the the marker is or not a Fluid_Load marker.
   */
  void SetMarkerAllFluidLoad(unsigned short marker, unsigned short interface) {
    markerAllFluidLoad[marker] = interface;
  }

  /*!
   * \brief Set if a marker <i>val_marker</i> is going to be customized in Python <i>val_PyCustom</i>
   *        (read from the config file).
   * \param[in] marker - Index of the marker in which we are interested.
   * \param[in] pyCustom - 0 or 1 depending if the the marker is going to be customized in Python.
   */
  void SetMarkerAllPyCustom(unsigned short marker, unsigned short pyCustom) { markerAllPyCustom[marker] = pyCustom; }

  /*!
   * \brief Set if a marker <i>val_marker</i> is going to be periodic <i>val_perbound</i>
   *        (read from the config file).
   * \param[in] marker - Index of the marker in which we are interested.
   * \param[in] perbound - Index of the surface with the periodic boundary.
   */
  void SetMarkerAllPerBound(unsigned short marker, short perbound) { markerAllPerBound[marker] = perbound; }

  /*!
   * \brief Set if a marker <i>val_marker</i> is going to be sent or receive <i>val_index</i>
   *        from another domain.
   * \param[in] marker - 0 or 1 depending if the the marker is going to be moved.
   * \param[in] index - Index of the surface read from geometry file.
   */
  void SetMarkerAllSendRecv(unsigned short marker, short index) { markerAllSendRecv[marker] = index; }

  /*!
   * \brief Get the send-receive information for a marker <i>val_marker</i>.
   * \param[in] marker - 0 or 1 depending if the the marker is going to be moved.
   * \return If positive, the information is sended to that domain, in case negative
   *         the information is receive from that domain.
   */
  short GetMarkerAllSendRecv(unsigned short marker) const { return markerAllSendRecv[marker]; }

  /*!
   * \brief Get an internal index that identify the periodic boundary conditions.
   * \param[in] marker - Value of the marker that correspond with the periodic boundary.
   * \return The internal index of the periodic boundary condition.
   */
  short GetMarkerAllPerBound(unsigned short marker) const { return markerAllPerBound[marker]; }

  /*!
   * \brief Get the monitoring information for a marker <i>val_marker</i>.
   * \param[in] marker - 0 or 1 depending if the the marker is going to be monitored.
   * \return 0 or 1 depending if the marker is going to be monitored.
   */
  unsigned short GetMarkerAllMonitoring(unsigned short marker) const { return markerAllMonitoring[marker]; }

  /*!
   * \brief Get the monitoring information for a marker <i>val_marker</i>.
   * \param[in] marker - 0 or 1 depending if the the marker is going to be monitored.
   * \return 0 or 1 depending if the marker is going to be monitored.
   */
  unsigned short GetMarkerAllGeoEval(unsigned short marker) const { return markerAllGeoEval[marker]; }

  /*!
   * \brief Get the design information for a marker <i>val_marker</i>.
   * \param[in] marker - 0 or 1 depending if the the marker is going to be monitored.
   * \return 0 or 1 depending if the marker is going to be monitored.
   */
  unsigned short GetMarkerAllDesigning(unsigned short marker) const { return markerAllDesigning[marker]; }

  /*!
   * \brief Get the plotting information for a marker <i>val_marker</i>.
   * \param[in] marker - 0 or 1 depending if the the marker is going to be moved.
   * \return 0 or 1 depending if the marker is going to be plotted.
   */
  unsigned short GetMarkerAllPlotting(unsigned short marker) const { return markerAllPlotting[marker]; }

  /*!
   * \brief Get the plotting information for a marker <i>val_marker</i>.
   * \param[in] marker - 0 or 1 depending if the the marker is going to be moved.
   * \return 0 or 1 depending if the marker is going to be plotted.
   */
  unsigned short GetMarkerAllAnalyze(unsigned short marker) const { return markerAllAnalyze[marker]; }

  /*!
   * \brief Get the FSI interface information for a marker <i>val_marker</i>.
   * \param[in] marker - 0 or 1 depending if the the marker is going to be moved.
   * \return 0 or 1 depending if the marker is part of the FSI interface.
   */
  unsigned short GetMarkerAllZoneInterface(unsigned short marker) const { return markerAllZoneInterface[marker]; }

  /*!
   * \brief Get the MixingPlane interface information for a marker <i>val_marker</i>.
   * \param[in] marker value of the marker on the grid.
   * \return 0 if is not part of the MixingPlane Interface and greater than 1 if it is part.
   */
  unsigned short GetMarkerAllMixingPlaneInterface(unsigned short marker) const {
    return markerAllMixingPlaneInterface[marker];
  }

  /*!
   * \brief Get the Turbomachinery information for a marker <i>val_marker</i>.
   * \param[in] marker value of the marker on the grid.
   * \return 0 if is not part of the Turbomachinery and greater than 1 if it is part.
   */
  unsigned short GetMarkerAllTurbomachinery(unsigned short marker) const { return markerAllTurbomachinery[marker]; }

  /*!
   * \brief Get the Turbomachinery flag information for a marker <i>val_marker</i>.
   * \param[in] marker value of the marker on the grid.
   * \return 0 if is not part of the Turbomachinery, flag INFLOW or OUTFLOW if it is part.
   */
  unsigned short GetMarkerAllTurbomachineryFlag(unsigned short marker) const {
    return markerAllTurbomachineryFlag[marker];
  }

  /*!
   * \brief Get the Giles boundary information for a marker <i>val_marker</i>.
   * \param[in] marker value of the marker on the grid.
   * \return 0 if is not part of the MixingPlane Interface and greater than 1 if it is part.
   */
  unsigned short GetMarkerAllGiles(unsigned short marker) const { return markerAllGiles[marker]; }

  /*!
   * \brief Get the number of FSI interface markers <i>val_marker</i>.
   * \param[in] void.
   * \return Number of markers belonging to the FSI interface.
   */
  unsigned short GetMarkerNZoneInterface(void) const { return nMarkerZoneInterface; }

  /*!
   * \brief Get the contact resistance value of a specified interface.
   * \param[in] interface interface index.
   * \return Contact resistance value (zero by default).
   */
  su2double GetContactResistance(unsigned short interface) const {
    return (nMarkerContactResistance > 0) ? chtContactResistance[interface] : 0.0;
  }

  /*!
   * \brief Get the DV information for a marker <i>val_marker</i>.
   * \param[in] marker - 0 or 1 depending if the the marker is going to be affected by design variables.
   * \return 0 or 1 depending if the marker is going to be affected by design variables.
   */
  unsigned short GetMarkerAllDV(unsigned short marker) const { return markerAllDV[marker]; }

  /*!
   * \brief Get the motion information for a marker <i>val_marker</i>.
   * \param[in] marker - 0 or 1 depending if the the marker is going to be moved.
   * \return 0 or 1 depending if the marker is going to be moved.
   */
  unsigned short GetMarkerAllMoving(unsigned short marker) const { return markerAllMoving[marker]; }

  /*!
   * \brief Get the information if gradient treatment uses a marker <i>val_marker</i>.
   * \param[in] marker
   * \return 0 or 1 depending if the marker is going to be selected.
   */
  unsigned short GetMarkerAllSobolevBC(unsigned short marker) const { return markerAllSobolevBC[marker]; }

  /*!
   * \brief Get whether marker <i>val_marker</i> is a DEFORM_MESH marker
   * \param[in] marker - 0 or 1 depending if the the marker belongs to the DEFORM_MESH subset.
   * \return 0 or 1 depending if the marker belongs to the DEFORM_MESH subset.
   */
  unsigned short GetMarkerAllDeformMesh(unsigned short marker) const { return markerAllDeformMesh[marker]; }

  /*!
   * \brief Get whether marker <i>val_marker</i> is a DEFORM_MESH_SYM_PLANE marker
   * \param[in] marker - 0 or 1 depending if the the marker belongs to the DEFORM_MESH_SYM_PLANE subset.
   * \return 0 or 1 depending if the marker belongs to the DEFORM_MESH_SYM_PLANE subset.
   */
  unsigned short GetMarkerAllDeformMeshSymPlane(unsigned short marker) const {
    return markerAllDeformMeshSymPlane[marker];
  }

  /*!
   * \brief Get whether marker <i>val_marker</i> is a DEFORM_MESH_SYM_PLANE marker
   * \param[in] marker - 0 or 1 depending if the the marker belongs to the DEFORM_MESH_SYM_PLANE subset.
   * \return 0 or 1 depending if the marker belongs to the DEFORM_MESH_SYM_PLANE subset.
   */
  unsigned short GetMarkerAllDeformMeshInternal(unsigned short marker) const {
    return markerAllDeformMeshInternal[marker];
  }

  /*!
   * \brief Get whether marker <i>val_marker</i> is a Fluid_Load marker
   * \param[in] marker - 0 or 1 depending if the the marker belongs to the Fluid_Load subset.
   * \return 0 or 1 depending if the marker belongs to the Fluid_Load subset.
   */
  unsigned short GetMarkerAllFluidLoad(unsigned short marker) const { return markerAllFluidLoad[marker]; }

  /*!
   * \brief Get the Python customization for a marker <i>val_marker</i>.
   * \param[in] marker - Index of the marker in which we are interested.
   * \return 0 or 1 depending if the marker is going to be customized in Python.
   */
  unsigned short GetMarkerAllPyCustom(unsigned short marker) const { return markerAllPyCustom[marker]; }

  /*!
   * \brief Get the airfoil sections in the slicing process.
   * \param[in] section - Index of the section.
   * \return Coordinate of the airfoil to slice.
   */
  su2double GetLocationStations(unsigned short section) const { return locationStations[section]; }

  /*!
   * \brief Get the defintion of the nacelle location.
   * \param[in] index - Index of the section.
   * \return Coordinate of the nacelle location.
   */
  su2double GetNacelleLocation(unsigned short index) const { return nacelleLocation[index]; }

  /*!
   * \brief Get the multigrid options struct.
   */
  const CMGOptions& GetMGOptions() const { return mgOptions; }

  /*!
   * \brief plane of the FFD (I axis) that should be fixed.
   * \param[in] index - Index of the arrray with all the planes in the I direction that should be fixed.
   * \return Index of the plane that is going to be freeze.
   */
  short GetFFDFixIDir(unsigned short index) const { return ffdFixIDir[index]; }

  /*!
   * \brief plane of the FFD (J axis) that should be fixed.
   * \param[in] index - Index of the arrray with all the planes in the J direction that should be fixed.
   * \return Index of the plane that is going to be freeze.
   */
  short GetFFDFixJDir(unsigned short index) const { return ffdFixJDir[index]; }

  /*!
   * \brief plane of the FFD (K axis) that should be fixed.
   * \param[in] index - Index of the arrray with all the planes in the K direction that should be fixed.
   * \return Index of the plane that is going to be freeze.
   */
  short GetFFDFixKDir(unsigned short index) const { return ffdFixKDir[index]; }

  /*!
   * \brief Get the number of planes to fix in the I direction.
   * \return Number of planes to fix in the I direction.
   */
  unsigned short GetnFFDFixIDir(void) const { return nFFDFixIDir; }

  /*!
   * \brief Get the number of planes to fix in the J direction.
   * \return Number of planes to fix in the J direction.
   */
  unsigned short GetnFFDFixJDir(void) const { return nFFDFixJDir; }

  /*!
   * \brief Get the number of planes to fix in the K direction.
   * \return Number of planes to fix in the K direction.
   */
  unsigned short GetnFFDFixKDir(void) const { return nFFDFixKDir; }

  /*!
   * \brief Governing equations of the flow (it can be different from the run time equation).
   * \param[in] val_zone - Zone where the soler is applied.
   * \return Governing equation that we are solving.
   */
  MainSolver GetKindSolver(void) const { return kindSolver; }

  /*!
   * \brief Return true if a fluid solver is in use.
   */
  bool GetFluidProblem(void) const {
    switch (kindSolver) {
      case MainSolver::EULER:
      case MainSolver::NAVIER_STOKES:
      case MainSolver::RANS:
      case MainSolver::INC_EULER:
      case MainSolver::INC_NAVIER_STOKES:
      case MainSolver::INC_RANS:
      case MainSolver::NEMO_EULER:
      case MainSolver::NEMO_NAVIER_STOKES:
      case MainSolver::DISC_ADJ_INC_EULER:
      case MainSolver::DISC_ADJ_INC_NAVIER_STOKES:
      case MainSolver::DISC_ADJ_INC_RANS:
      case MainSolver::DISC_ADJ_EULER:
      case MainSolver::DISC_ADJ_NAVIER_STOKES:
      case MainSolver::DISC_ADJ_RANS:
        return true;
      default:
        return false;
    }
  }

  /*!
   * \brief Return true if a structural solver is in use.
   */
  bool GetStructuralProblem(void) const {
    return (kindSolver == MainSolver::FEM_ELASTICITY) || (kindSolver == MainSolver::DISC_ADJ_FEM);
  }

  /*!
   * \brief Return true if a heat solver is in use.
   */
  bool GetHeatProblem(void) const {
    return (kindSolver == MainSolver::HEAT_EQUATION) || (kindSolver == MainSolver::DISC_ADJ_HEAT);
  }

  /*!
   * \brief Return true if a high order FEM solver is in use.
   */
  bool GetFEMSolver(void) const {
    switch (kindSolver) {
      case MainSolver::FEM_EULER:
      case MainSolver::FEM_NAVIER_STOKES:
      case MainSolver::FEM_RANS:
      case MainSolver::FEM_LES:
      case MainSolver::DISC_ADJ_FEM_EULER:
      case MainSolver::DISC_ADJ_FEM_NS:
      case MainSolver::DISC_ADJ_FEM_RANS:
        return true;
      default:
        return false;
    }
  }

  /*!
   * \brief Return true if a NEMO solver is in use.
   */
  bool GetNEMOProblem(void) const {
    switch (kindSolver) {
      case MainSolver::NEMO_EULER:
      case MainSolver::NEMO_NAVIER_STOKES:
        return true;
      default:
        return false;
    }
  }

  /*!
   * \brief Return true if an AUSM method is in use.
   */
  bool GetAUSMMethod(void) const {
    switch (kindUpwindFlow) {
      case UPWIND::AUSM:
      case UPWIND::AUSMPLUSUP:
      case UPWIND::AUSMPLUSUP2:
      case UPWIND::AUSMPLUSM:
        return true;
      default:
        return false;
    }
  }

  /*!
   * \brief Kind of Multizone Solver.
   * \return Governing equation that we are solving.
   */
  EnumMultizone GetKindMZSolver(void) const { return kindMZSolver; }

  /*!
   * \brief Governing equations of the flow (it can be different from the run time equation).
   * \param[in] val_zone - Zone where the soler is applied.
   * \return Governing equation that we are solving.
   */
  EnumRegime GetKindRegime(void) const { return kindRegime; }

  /*!
   * \brief Kind of incompressible solver formulation.
   * \return Kind of incompressible solver.
   */
  IncompSystem GetKindIncompSystem(void) const { return kindIncompSystem; }

  /*!
   * \brief Kind of iteration used for pressure based iterations.
   * \return Kind of iteration used for pressure based iterations.
   */
  PBITER GetKindPBIter(void) const { return kindPBIter; }

  /*!
   * \brief Governing equations of the flow (it can be different from the run time equation).
   * \param[in] val_zone - Zone where the soler is applied.
   * \return Governing equation that we are solving.
   */
  unsigned short GetSystemMeasurements(void) const { return systemMeasurements; }

  /*!
   * \brief Gas model that we are using.
   * \return Gas model that we are using.
   */
  string GetGasModel(void) const { return gasModel; }

  /*!
   * \brief Get the transport coefficient model.
   * \return Index of transport coefficient model.
   */
  TRANSCOEFFMODEL GetKindTransCoeffModel(void) const { return kindTransCoeffModel; }

  /*!
   * \brief Get the total number of heat flux markers.
   * \return Total number of heat flux markers.
   */
  unsigned short GetnWallCatalytic(void) const { return nWallCatalytic; }

  /*!
   * \brief Get the name of the surface defined in the geometry file.
   * \param[in] marker - Value of the marker in which we are interested.
   * \return Name that is in the geometry file for the surface that
   *         has the marker <i>val_marker</i>.
   */
  string GetWallCatalyticTagBound(unsigned short marker) const { return wallCatalytic[marker]; }

  /*!
   * \brief Get wall catalytic efficiency.
   * \return wall catalytic efficiency value.
   */
  su2double GetCatalyticEfficiency(void) const { return catalyticEfficiency; }

  /*!
   * \brief Fluid model that we are using.
   * \return Fluid model that we are using.
   */
  unsigned short GetKindFluidModel(void) const { return kindFluidModel; }

  /*!
   * \brief Returns the name of the fluid we are using in CoolProp.
   */
  string GetFluidName(void) const { return fluidName; }

  /*!
   * \brief Returns the options of the Cantera detailed chemistry model.
   */
  const CanteraOptions& GetCanteraParsedOptions() const { return canteraParsedOptions; }

  /*!
   * \brief Returns the transport model used in Cantera.
   */
  const string& GetTransportModel() const { return canteraParsedOptions.transportModel; }

  /*!
   * \brief Returns the chemical reaction mechanism file used in Cantera.
   */
  const string& GetChemicalMechanismFile() const { return canteraParsedOptions.mechanismFile; }

  /*!
   * \brief Returns the name of the phase in the chemical reaction mechanism file used in Cantera.
   */
  const string& GetPhaseName() const { return canteraParsedOptions.phaseName; }

  /*!
   * \brief Returns the number of entries of CANTERA_SPECIES_NAMES, zero if all mechanism species are used.
   */
  unsigned short GetnCanteraSpeciesNames() const { return canteraParsedOptions.nSpeciesNames; }

  /*!
   * \brief Returns the name of a species of the Cantera mixture, checked against the number of names.
   */
  const string& GetChemicalGasComposition(unsigned short index = 0) const {
    if (index >= canteraParsedOptions.nSpeciesNames) {
      SU2_MPI::Error("Index out of range for CANTERA_SPECIES_NAMES.", CURRENT_FUNCTION);
    }
    return canteraParsedOptions.speciesNames[index];
  }

  /*!
   * \brief Returns the label of a transported species in output fields: its name for Cantera if given, otherwise its
   * index.
   */
  string GetSpeciesLabel(unsigned short index) const {
    const bool named = (kindFluidModel == FLUID_CANTERA) && (canteraParsedOptions.nSpeciesNames != 0);
    return named ? GetChemicalGasComposition(index) : to_string(index);
  }

  /*!
   * \brief Get information about the Combustion-Detailed chemistry using Cantera.
   * \return <code>TRUE</code> if combustion-detailed chemistry using Cantera is used; otherwise <code>FALSE</code>.
   */
  bool GetCanteraCombustion() const { return canteraParsedOptions.combustion; }

  /*!
   * \brief Get whether the diagonal chemical sink Jacobian is added to the implicit species equations.
   */
  bool GetChemicalSourceJacobian() const { return canteraParsedOptions.sourceJacobian; }

  /*!
   * \brief Get the temperature below which the chemical source terms are set to zero.
   */
  su2double GetCanteraDCMinTemp() const { return canteraParsedOptions.minTemperature; }

  /*!
   * \brief Get whether the species diffusion fluxes are corrected to sum to zero.
   */
  bool GetCanteraCorrectionVelocity() const { return canteraParsedOptions.correctionVelocity; }

  /*!
   * \brief Get High temperature applied during spark ignition.
   * \return Spark Temperature.
   */
  su2double GetSparkTemperature() const { return canteraParsedOptions.sparkTemperature; }

  /*!
   * \brief Whether the fluid is a mixture of transported species with their own enthalpy diffusion
   *        (FLUID_MIXTURE or FLUID_CANTERA).
   */
  bool GetMulticomponentFluid() const { return (kindFluidModel == FLUID_MIXTURE) || (kindFluidModel == FLUID_CANTERA); }

  /*!
   * \brief Option to define the density model for incompressible flows.
   * \return Density model option
   */
  IncDensitymodel GetKindDensityModel() const { return kindDensityModel; }

  /*!
   * \brief Selection of variable density option for incompressible flows.
   * \return Flag for variable density for incompressible flows.
   */
  bool GetVariableDensityModel() const { return variableDensity; }

  /*!
   * \brief Flag for whether to solve the energy equation for incompressible flows.
   * \return Flag for energy equation
   */
  bool GetEnergyEquation(void) const { return energyEquation; }

  /*!
   * \brief free stream option to initialize the solution
   * \return free stream option
   */
  FreestreamOption GetKindFreeStreamOption() const { return kindFreeStreamOption; }

  /*!
   * \brief free stream option to initialize the solution
   * \return free stream option
   */
  unsigned short GetKindInitOption(void) const { return kindInitOption; }

  /*!
   * \brief Get the initialization option of the incompressible solver.
   * \return Initialization option of the incompressible solver.
   */
  InitOptionInc GetKindInitOptionInc() const { return kindInitOptionInc; }

  /*!
   * \brief Get the value of the critical pressure.
   * \return Critical pressure.
   */
  su2double GetPressureCritical(void) const { return pressureCritical; }

  /*!
   * \brief Get the value of the critical temperature.
   * \return Critical temperature.
   */
  su2double GetTemperatureCritical(void) const { return temperatureCritical; }

  /*!
   * \brief Get the value of the critical pressure.
   * \return Critical pressure.
   */
  su2double GetAcentricFactor(void) const { return acentricFactor; }

  /*!
   * \brief Get the value of the viscosity model.
   * \return Viscosity model.
   */
  VISCOSITYMODEL GetKindViscosityModel() const { return kindViscosityModel; }

  /*!
   * \brief Get the value of the mixing model for viscosity.
   * \return Mixing Viscosity model.
   */
  MIXINGVISCOSITYMODEL GetKindMixingViscosityModel() const { return kindMixingViscosityModel; }

  /*!
   * \brief Get the value of the thermal conductivity model.
   * \return Conductivity model.
   */
  CONDUCTIVITYMODEL GetKindConductivityModel() const { return kindConductivityModel; }

  /*!
   * \brief Get the value of the turbulent thermal conductivity model.
   * \return Turbulent conductivity model.
   */
  ConductivitymodelTurb GetKindConductivityModelTurb() const { return kindConductivityModelTurb; }

  /*!
   * \brief Get the value of the mass diffusivity model.
   * \return Mass diffusivity model.
   */
  DIFFUSIVITYMODEL GetKindDiffusivityModel(void) const { return kindDiffusivityModel; }

  /*!
   * \brief Get the value of the constant viscosity.
   * \return Constant viscosity.
   */
  su2double GetMuConstant(unsigned short index = 0) const { return muConstant[index]; }

  /*!
   * \brief Get the value of the non-dimensional constant viscosity.
   * \return Non-dimensional constant viscosity.
   */
  su2double GetMuConstantND(unsigned short index = 0) const { return muConstant[index] / viscosityRef; }

  /*!
   * \brief Get the value of the thermal conductivity.
   * \return Thermal conductivity.
   */
  su2double GetThermalConductivityConstant(unsigned short index = 0) const {
    return thermalConductivityConstant[index];
  }

  /*!
   * \brief Get the value of the non-dimensional thermal conductivity.
   * \return Non-dimensional thermal conductivity.
   */
  su2double GetThermalConductivityConstantND(unsigned short index = 0) const {
    return thermalConductivityConstant[index] / thermalConductivityRef;
  }

  /*!
   * \brief Get the value of the constant mass diffusivity for scalar transport.
   * \return Constant mass diffusivity.
   */
  su2double GetDiffusivityConstant(void) const { return diffusivityConstant; }

  /*!
   * \brief Get the value of the non-dimensional constant mass diffusivity.
   * \return Non-dimensional constant mass diffusivity.
   */
  su2double GetDiffusivityConstantND(void) const { return diffusivityConstantND; }

  /*!
   * \brief Get the value of the laminar Schmidt number for scalar transport.
   * \return Laminar Schmidt number for scalar transport.
   */
  su2double GetSchmidtNumberLaminar(void) const { return schmidtNumberLaminar; }

  /*!
   * \brief Get the value of the turbulent Schmidt number for scalar transport.
   * \return Turbulent Schmidt number for scalar transport.
   */
  su2double GetSchmidtNumberTurbulent(void) const { return schmidtNumberTurbulent; }

  /*!
   * \brief Get the value of the Lewis number for each species.
   * \return Lewis Number.
   */
  su2double GetConstantLewisNumber(unsigned short index = 0) const { return constantLewisNumber[index]; }

  /*!
   * \brief Get the value of the reference viscosity for Sutherland model.
   * \return The reference viscosity.
   */
  su2double GetMuRef(unsigned short index = 0) const { return muRef[index]; }

  /*!
   * \brief Get the value of the non-dimensional reference viscosity for Sutherland model.
   * \return The non-dimensional reference viscosity.
   */
  su2double GetMuRefND(unsigned short index = 0) const { return muRef[index] / viscosityRef; }

  /*!
   * \brief Get the value of the reference temperature for Sutherland model.
   * \return The reference temperature.
   */
  su2double GetMuTemperatureRef(unsigned short index = 0) const { return muTemperatureRef[index]; }

  /*!
   * \brief Get the value of the non-dimensional reference temperature for Sutherland model.
   * \return The non-dimensional reference temperature.
   */
  su2double GetMuTemperatureRefND(unsigned short index = 0) const { return muTemperatureRef[index] / temperatureRef; }

  /*!
   * \brief Get the value of the reference S for Sutherland model.
   * \return The reference S.
   */
  su2double GetMuS(unsigned short index = 0) const { return muS[index]; }

  /*!
   * \brief Get the value of the non-dimensional reference S for Sutherland model.
   * \return The non-dimensional reference S.
   */
  su2double GetMuSND(unsigned short index = 0) const { return muS[index] / temperatureRef; }

  /*!
   * \brief Get the number of coefficients in the temperature polynomial models.
   * \return The the number of coefficients in the temperature polynomial models.
   */
  unsigned short GetnPolyCoeffs(void) const { return N_POLY_COEFFS; }

  /*!
   * \brief Get the temperature polynomial coefficient for specific heat Cp.
   * \param[in] index - Index of the array with all polynomial coefficients.
   * \return Temperature polynomial coefficient for specific heat Cp.
   */
  su2double GetCpPolyCoeff(unsigned short index) const { return cpPolycoeffs[index]; }

  /*!
   * \brief Get the temperature polynomial coefficient for specific heat Cp.
   * \param[in] index - Index of the array with all polynomial coefficients.
   * \return Temperature polynomial coefficient for specific heat Cp.
   */
  su2double GetCpPolyCoeffND(unsigned short index) const { return cpPolyCoefficientsND[index]; }

  /*!
   * \brief Get the temperature polynomial coefficient for viscosity.
   * \param[in] index - Index of the array with all polynomial coefficients.
   * \return Temperature polynomial coefficient for viscosity.
   */
  su2double GetMuPolyCoeff(unsigned short index) const { return muPolycoeffs[index]; }

  /*!
   * \brief Get the temperature polynomial coefficient for viscosity.
   * \param[in] index - Index of the array with all polynomial coefficients.
   * \return Non-dimensional temperature polynomial coefficient for viscosity.
   */
  su2double GetMuPolyCoeffND(unsigned short index) const { return muPolyCoefficientsND[index]; }

  /*!
   * \brief Get the temperature polynomial coefficients for viscosity.
   * \return Non-dimensional temperature polynomial coefficients for viscosity.
   */
  const su2double* GetMuPolyCoeffND(void) const { return muPolyCoefficientsND.data(); }

  /*!
   * \brief Get the temperature polynomial coefficient for thermal conductivity.
   * \param[in] index - Index of the array with all polynomial coefficients.
   * \return Temperature polynomial coefficient for thermal conductivity.
   */
  su2double GetKtPolyCoeff(unsigned short index) const { return ktPolycoeffs[index]; }

  /*!
   * \brief Get the temperature polynomial coefficient for thermal conductivity.
   * \param[in] index - Index of the array with all polynomial coefficients.
   * \return Non-dimensional temperature polynomial coefficient for thermal conductivity.
   */
  su2double GetKtPolyCoeffND(unsigned short index) const { return ktPolyCoefficientsND[index]; }

  /*!
   * \brief Get the temperature polynomial coefficients for thermal conductivity.
   * \return Non-dimensional temperature polynomial coefficients for thermal conductivity.
   */
  const su2double* GetKtPolyCoeffND(void) const { return ktPolyCoefficientsND.data(); }

  /*!
   * \brief Set the temperature polynomial coefficient for specific heat Cp.
   * \param[in] coeff - Temperature polynomial coefficient for specific heat Cp.
   * \param[in] index - Index of the array with all polynomial coefficients.
   */
  void SetCpPolyCoeffND(su2double coeff, unsigned short index) { cpPolyCoefficientsND[index] = coeff; }

  /*!
   * \brief Set the temperature polynomial coefficient for viscosity.
   * \param[in] coeff - Non-dimensional temperature polynomial coefficient for viscosity.
   * \param[in] index - Index of the array with all polynomial coefficients.
   */
  void SetMuPolyCoeffND(su2double coeff, unsigned short index) { muPolyCoefficientsND[index] = coeff; }

  /*!
   * \brief Set the temperature polynomial coefficient for thermal conductivity.
   * \param[in] coeff - Non-dimensional temperature polynomial coefficient for thermal conductivity.
   * \param[in] index - Index of the array with all polynomial coefficients.
   */
  void SetKtPolyCoeffND(su2double coeff, unsigned short index) { ktPolyCoefficientsND[index] = coeff; }

  /*!
   * \brief Set the value of the non-dimensional constant mass diffusivity.
   */
  void SetDiffusivityConstantND(su2double diffusivityConst) { diffusivityConstantND = diffusivityConst; }

  /*!
   * \brief Get the kind of method for computation of spatial gradients used for viscous and source terms.
   * \return Numerical method for computation of spatial gradients used for viscous and source terms.
   */
  unsigned short GetKindGradientMethod(void) const { return kindGradientMethod; }

  /*!
   * \brief Get the kind of method for computation of spatial gradients used for upwind reconstruction.
   * \return Numerical method for computation of spatial gradients used for upwind reconstruction.
   */
  unsigned short GetKindGradientMethodRecon(void) const { return kindGradientMethodRecon; }

  /*!
   * \brief Get flag for whether a second gradient calculation is required for upwind reconstruction alone.
   * \return <code>TRUE</code> means that a second gradient will be calculated for upwind reconstruction.
   */
  bool GetReconstructionGradientRequired(void) const { return reconstructionGradientRequired; }

  /*!
   * \brief Get flag for whether a least-squares gradient method is being applied.
   * \return <code>TRUE</code> means that a least-squares gradient method is being applied.
   */
  bool GetLeastSquaresRequired(void) const { return leastSquaresRequired; }

  /*!
   * \brief Get the kind of solver for the implicit solver.
   * \return Numerical solver for implicit formulation (solving the linear system).
   */
  unsigned short GetKindLinearSolver(void) const { return kindLinearSolver; }

  /*!
   * \brief Get the inner linear solver used in nested Krylov linear solvers.
   */
  LinearSolverInner GetKindLinearSolverInner(void) const { return kindLinearSolverInner; }

  /*!
   * \brief Get the kind of preconditioner for the implicit solver.
   * \return Numerical preconditioner for implicit formulation (solving the linear system).
   */
  unsigned short GetKindLinearSolverPrec(void) const { return kindLinearSolverPrec; }

  /*!
   * \brief Get the kind of preconditioner for the linear solver of the poisson problem.
   * \return Numerical preconditioner for poisson equation (solving the linear system).
   */
  unsigned short GetKindPoissonLinearSolverPrec(void) const { return kindPoissonLinearSolverPrec; }

  /*!
   * \brief Get the kind of solver for the implicit solver.
   * \return Numerical solver for implicit formulation (solving the linear system).
   */
  unsigned short GetKindDeformLinearSolver(void) const { return kindDeformLinearSolver; }

  /*!
   * \brief Get the kind of solver for the poisson equation.
   * \return Numerical solver for poisson equation (solving the linear system).
   */
  unsigned short GetKindPoissonLinearSolver(void) const { return kindPoissonLinearSolver; }

  /*!
   * \brief Get min error of the linear solver for the implicit formulation.
   * \return Min error of the linear solver for the implicit formulation.
   */
  su2double GetLinearSolverError(void) const { return linearSolverError; }

  /*!
   * \brief Get min error of the linear solver for the implicit formulation.
   * \return Min error of the linear solver for the implicit formulation.
   */
  su2double GetDeformLinearSolverError(void) const { return deformLinearSolverError; }

  /*!
   * \brief Get min error of the linear solver for the poisson equation.
   * \return Min error of the linear solver for the poisson equation.
   */
  su2double GetPoissonLinearSolverError(void) const { return poissonLinearSolverError; }

  /*!
   * \brief Get max number of iterations of the linear solver for the implicit formulation.
   * \return Max number of iterations of the linear solver for the implicit formulation.
   */
  unsigned long GetLinearSolverIter(void) const { return linearSolverIter; }

  /*!
   * \brief Get max number of iterations of the linear solver for the poisson equation.
   * \return Max number of iterations of the linear solver for the poisson equation.
   */
  unsigned long GetPoissonLinearSolverIter(void) const { return poissonLinearSolverIter; }

  /*!
   * \brief Get max number of iterations of the linear solver for the implicit formulation.
   * \return Max number of iterations of the linear solver for the implicit formulation.
   */
  unsigned long GetDeformLinearSolverIter(void) const { return deformLinearSolverIter; }

  /*!
   * \brief Get the ILU preconditioner options (fill-in level, OMP level scheduling, GPU build
   *        sweeps), see CIluOptions.
   */
  const CIluOptions& GetIluOptions(void) const { return iluOptions; }

  /*!
   * \brief Get the SIMPLE (and PISO) algorithm options, see CSIMPLE_Options.
   */
  const CSIMPLEOptions& GetSIMPLEOptions(void) const { return simpleOptions; }

  /*!
   * \brief Get restart frequency of the linear solver for the implicit formulation.
   * \return Restart frequency of the linear solver for the implicit formulation.
   */
  unsigned long GetLinearSolverRestartFrequency(void) const { return linearSolverRestartFrequency; }

  /*!
   * \brief Get the number of vectors used for deflated restarts.
   */
  unsigned long GetLinearSolverRestartDeflation(void) const { return linearSolverRestartDeflation; }

  /*!
   * \brief Get the relaxation factor for iterative linear smoothers.
   * \return Relaxation factor.
   */
  su2double GetLinearSolverSmootherRelaxation(void) const { return linearSolverSmootherRelaxation; }

  /*!
   * \brief Get the relaxation factor for solution updates of adjoint solvers.
   */
  su2double GetRelaxationFactorAdjoint(void) const { return relaxationFactorAdjoint; }

  /*!
   * \brief Get the relaxation coefficient of the CHT coupling.
   * \return relaxation coefficient of the CHT coupling.
   */
  su2double GetRelaxationFactorCHT(void) const { return relaxationFactorCHT; }

  /*!
   * \brief Get the maximum update ratio for flow variables- density and energy.
   * \return Maximum allowable update ratio for flow variables.
   */
  su2double GetMaxUpdateFractionFlow(void) const { return maxUpdateFlow; }

  /*!
   * \brief Get the maximum update ratio for SA variable nu_tilde.
   * \return Maximum allowable update ratio for SA variables.
   */
  su2double GetMaxUpdateFractionSA(void) const { return maxUpdateSA; }

  /*!
   * \brief Get the maximum update ratio for SST turbulence variables TKE and Omega.
   * \return Maximum allowable update ratio for SST variables.
   */
  su2double GetMaxUpdateFractionSST(void) const { return maxUpdateSST; }

  /*!
   * \brief Get the number of samples used in quasi-Newton methods.
   */
  unsigned short GetnQuasiNewtonSamples(void) const { return nQuasiNewtonSamples; }

  /*!
   * \brief Get whether to use vectorized numerics (if available).
   */
  bool GetUseVectorization(void) const { return useVectorization; }

  /*!
   * \brief Get whether to use a Newton-Krylov method.
   */
  bool GetNewtonKrylov(void) const { return newtonKrylov; }

  /*!
   * \brief Get Newton-Krylov integer parameters.
   */
  array<unsigned short, 4> GetNewtonKrylovIntParam() const { return nkIntParam; }

  /*!
   * \brief Get Newton-Krylov floating-point parameters.
   */
  array<su2double, 5> GetNewtonKrylovDblParam() const { return nkDblParam; }

  /*!
   * \brief Get the Newton-Krylov relaxation.
   */
  su2double GetNewtonKrylovRelaxation() const { return nkRelaxation; }

  /*!
   * \brief Set the Newton-Krylov relaxation.
   */
  void SetNewtonKrylovRelaxation(const su2double& valRelaxation) { nkRelaxation = valRelaxation; }

  /*!
   * \brief Returns the MSW alpha (coefficient of the state blending weight).
   */
  su2double GetMSWAlpha(void) const { return mswAlpha; }

  /*!
   * \brief Returns the Roe kappa (multipler of the dissipation term).
   */
  su2double GetRoeKappa(void) const { return roeKappa; }

  /*!
   * \brief Get the wing semi span.
   * \return value of the wing semi span.
   */
  su2double GetSemiSpan(void) const { return semiSpan; }

  /*!
   * \brief Get the kind of solver for the implicit solver.
   * \return Numerical solver for implicit formulation (solving the linear system).
   */
  unsigned short GetKindDiscAdjLinearSolver(void) const { return kindDiscAdjLinearSolver; }

  /*!
   * \brief Get the kind of preconditioner for the implicit solver.
   * \return Numerical preconditioner for implicit formulation (solving the linear system).
   */
  unsigned short GetKindDiscAdjLinearPrec(void) const { return kindDiscAdjLinearPrec; }

  /*!
   * \brief Get the kind of preconditioner for the implicit solver.
   * \return Numerical preconditioner for implicit formulation (solving the linear system).
   */
  unsigned short GetKindDeformLinearSolverPrec(void) const { return kindDeformLinearSolverPrec; }

  /*!
   * \brief Get the entropy fix.
   * \return Vaule of the entropy fix.
   */
  su2double GetEntropyFixCoeff(void) const { return entropyFixCoeff; }

  /*!
   * \brief Get CFL reduction factor for adjoint turbulence model.
   * \return CFL reduction factor.
   */
  su2double GetCFLRedCoeffAdjTurb(void) const { return cflRedCoeffAdjTurb; }

  /*!
   * \brief Get the number of nonlinear increments for mesh deformation.
   * \return Number of nonlinear increments for mesh deformation.
   */
  unsigned long GetGridDefNonlinearIter(void) const { return gridDefNonlinearIter; }

  /*!
   * \brief Get information about whether the mesh will be deformed using pseudo linear elasticity.
   * \return <code>TRUE</code> means that grid deformation is active.
   */
  bool GetDeformMesh(void) const { return deformMesh; }

  /*!
   * \brief Get information about writing grid deformation residuals to the console.
   * \return <code>TRUE</code> means that grid deformation residuals will be written to the console.
   */
  bool GetDeformOutput(void) const { return deformOutput; }

  /*!
   * \brief Get factor to multiply smallest volume for deform tolerance.
   * \return Factor to multiply smallest volume for deform tolerance.
   */
  su2double GetDeformCoeff(void) const { return deformCoeff; }

  /*!
   * \brief Get limit for the volumetric deformation.
   * \return Distance to the surface to be deformed.
   */
  su2double GetDeformLimit(void) const { return deformLimit; }

  /*!
   * \brief Get Young's modulus for deformation (constant stiffness deformation)
   */
  su2double GetDeformElasticityMod(void) const { return deformElasticityMod; }

  /*!
   * \brief Get Poisson's ratio for deformation (constant stiffness deformation)
   * \
   */
  su2double GetDeformPoissonRatio(void) const { return deformPoissonRatio; }

  /*!
   * \brief Get the type of stiffness to impose for FEA mesh deformation.
   * \return type of stiffness to impose for FEA mesh deformation.
   */
  unsigned short GetDeformStiffnessType(void) const { return deformStiffnessType; }

  /*!
   * \brief Get the size of the layer of highest stiffness for wall distance-based mesh stiffness.
   */
  su2double GetDeformStiffLayerSize(void) const { return deformStiffLayerSize; }

  /*!
   * \brief Define the FFD box with a symetry plane.
   * \return <code>TRUE</code> if there is a symmetry plane in the FFD; otherwise <code>FALSE</code>.
   */
  bool GetFFDSymmetryPlane(void) const { return ffdSymmetryPlane; }

  /*!
   * \brief Get the type of mesh deformation method.
   * \return type of mesh deformation.
   */
  DeformKind GetDeformKind() const { return deformKind; }

  /*!
   * \brief Determines use of data reduction methods for RBF mesh deformation.
   * \return <code>TRUE</code> means that data reduction is used.
   */
  const CRBFParam& GetRBFParam(void) const { return rbfParam; }

  /*!
   * \brief Get the kind of SU2 software component.
   * \return Kind of the SU2 software component.
   */
  Su2Component GetKindSU2(void) const { return kindSU2; }

  /*!
   * \brief Get the kind of non-dimensionalization.
   * \return Kind of non-dimensionalization.
   */
  unsigned short GetRefNonDim(void) const { return refNonDim; }

  /*!
   * \brief Get the kind of incompressible non-dimensionalization.
   * \return Kind of incompressible non-dimensionalization.
   */
  unsigned short GetRefIncNonDim(void) const { return refIncNonDim; }

  /*!
   * \brief Set the kind of SU2 software component.
   * \return Kind of the SU2 software component.
   */
  void SetKindSU2(Su2Component kindSu2) { kindSU2 = kindSu2; }

  /*!
   * \brief Get the number of Turbulence Variables.
   * \return Number of Turbulence Variables.
   */
  unsigned short GetnTurbVar(void) const { return nTurbVar; }

  /*!
   * \brief Get the kind of the turbulence model.
   * \return Kind of the turbulence model.
   */
  TurbModel GetKindTurbModel(void) const { return kindTurbModel; }

  /*!
   * \brief Get the kind of the transition model.
   * \return Kind of the transion model.
   */
  TurbTransModel GetKindTransModel(void) const { return kindTransModel; }

  /*!
   * \brief Get the kind of the transition correlations.
   * \return Kind of the transition correlation.
   */
  TurbTransCorrelation GetKindTransCorrelation(void) const { return kindTransCorrelation; }

  /*!
   * \brief Get RMS roughness for Transtion model from config
   * \return Value of roughness.
   */
  su2double GethRoughness(void) const { return hRoughness; }

  /*!
   * \brief Get the kind of the species model.
   * \return Kind of the species model.
   */
  SpeciesModel GetKindSpeciesModel(void) const { return kindSpeciesModel; }

  /*!
   * \brief Get the kind of the subgrid scale model.
   * \return Kind of the subgrid scale model.
   */
  TurbSgsModel GetKindSGSModel(void) const { return kindSGSModel; }

  /*!
   * \brief Get the kind of time integration method.
   * \note This is the information that the code will use, the method will
   *       change in runtime depending of the specific equation (direct, adjoint,
   *       linearized) that is being solved.
   * \return Kind of time integration method.
   */
  unsigned short GetKindTimeIntScheme(void) const { return kindTimeNumScheme; }

  /*!
   * \brief Get the kind of convective numerical scheme.
   * \note This is the information that the code will use, the method will
   *       change in runtime depending of the specific equation (direct, adjoint,
   *       linearized) that is being solved.
   * \return Kind of the convective scheme.
   */
  unsigned short GetKindConvNumScheme(void) const { return kindConvNumScheme; }

  /*!
   * \brief Get kind of center scheme for the convective terms.
   * \note This is the information that the code will use, the method will
   *       change in runtime depending of the specific equation (direct, adjoint,
   *       linearized) that is being solved.
   * \return Kind of center scheme for the convective terms.
   */
  CENTERED GetKindCentered(void) const { return kindCentered; }

  /*!
   * \brief Get kind of upwind scheme for the convective terms.
   * \note This is the information that the code will use, the method will
   *       change in runtime depending of the specific equation (direct, adjoint,
   *       linearized) that is being solved.
   * \return Kind of upwind scheme for the convective terms.
   */
  UPWIND GetKindUpwind(void) const { return kindUpwind; }

  /*!
   * \brief Get if the upwind scheme used MUSCL or not.
   * \note This is the information that the code will use, the method will
   *       change in runtime depending of the specific equation (direct, adjoint,
   *       linearized) that is being solved.
   * \return MUSCL scheme.
   */
  bool GetMUSCL(void) const { return muscl; }

  /*!
   * \brief Get if the upwind scheme used MUSCL or not.
   * \return MUSCL scheme.
   */
  bool GetMUSCLFlow(void) const { return musclFlow; }

  /*!
   * \brief Get if the upwind scheme used MUSCL or not.
   * \return MUSCL scheme.
   */
  bool GetMUSCLAdjFlow(void) const { return musclAdjFlow; }

  /*!
   * \brief Get the blending coefficient for the U-MUSCL scheme.
   * \note This is the information that the code will use, the method will
   *       change in runtime depending of the specific equation (direct, adjoint,
   *       linearized) that is being solved.
   * \return Blending coefficient for the U-MUSCL scheme.
   */
  su2double GetMUSCLKappa(void) const { return musclKappa; }

  /*!
   * \brief Get the blending coefficient for the MUSCL scheme.
   * \return Blending coefficient for the MUSCL scheme.
   */
  su2double GetMUSCLKappaFlow(void) const { return musclKappaFlow; }

  /*!
   * \brief Get whether to "Use Accurate Jacobians" for AUSM+up(2) and SLAU(2).
   * \return yes/no.
   */
  bool GetUseAccurateJacobians(void) const { return useAccurateJacobians; }

  /*!
   * \brief Get whether to "Use Accurate Jacobians" for Standard SA turbulence model.
   * \return yes/no.
   */
  bool GetUseAccurateTurbJacobians(void) const { return useAccurateTurbJacobians; }

  /*!
   * \brief Get the kind of integration scheme (explicit or implicit)
   *        for the flow equations.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of integration scheme for the flow equations.
   */
  unsigned short GetKindTimeIntSchemeFlow(void) const { return kindTimeIntSchemeFlow; }

  /*!
   * \brief Get the kind of scheme (aliased or non-aliased) to be used in the
   *        predictor step of ADER-DG.
   * \return Kind of scheme used in the predictor step of ADER-DG.
   */
  unsigned short GetKindADERPredictor(void) const { return kindADERPredictor; }

  /*!
   * \brief Get the kind of integration scheme (explicit or implicit)
   *        for the flow equations.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of integration scheme for the plasma equations.
   */
  unsigned short GetKindTimeIntSchemeHeat(void) const { return kindTimeIntSchemeHeat; }

  /*!
   * \brief Get the kind of time stepping
   *        for the heat equation.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of time stepping for the heat equation.
   */
  unsigned short GetKindTimeStepHeat(void) const { return kindTimeStepHeat; }

  /*!
   * \brief Get the kind of integration scheme (explicit or implicit)
   *        for the flow equations.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of integration scheme for the plasma equations.
   */
  StructTimeInt GetKindTimeIntSchemeFEA(void) const { return kindTimeIntSchemeFEA; }

  /*!
   * \brief Get the kind of integration scheme (explicit or implicit)
   *        for the radiation equations.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of integration scheme for the radiation equations.
   */
  unsigned short GetKindTimeIntSchemeRadiation(void) const { return kindTimeIntSchemeRadiation; }

  /*!
   * \brief Get the kind of integration scheme (explicit or implicit)
   *        for the template equations.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of integration scheme for the plasma equations.
   */
  unsigned short GetKindTimeIntSchemeTemplate(void);

  /*!
   * \brief Get the kind of integration scheme (explicit or implicit)
   *        for the flow equations.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of integration scheme for the plasma equations.
   */
  StructSpaceIte GetKindSpaceIteSchemeFEA(void) const { return kindSpaceIteSchemeFEA; }

  /*!
   * \brief Get the kind of convective numerical scheme for the flow
   *        equations (centered or upwind).
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of convective numerical scheme for the flow equations.
   */
  unsigned short GetKindConvNumSchemeFlow(void) const { return kindConvNumSchemeFlow; }

  /*!
   * \brief Get the kind of convective numerical scheme for the flow
   *        equations (finite element).
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of convective numerical scheme for the flow equations.
   */
  unsigned short GetKindConvNumSchemeFEMFlow(void) const { return kindConvNumSchemeFEMFlow; }

  /*!
   * \brief Get the kind of convective numerical scheme for the template
   *        equations (centered or upwind).
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of convective numerical scheme for the flow equations.
   */
  unsigned short GetKindConvNumSchemeTemplate(void) const { return kindConvNumSchemeTemplate; }

  /*!
   * \brief Get the kind of center convective numerical scheme for the flow equations.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of center convective numerical scheme for the flow equations.
   */
  CENTERED GetKindCenteredFlow(void) const { return kindCenteredFlow; }

  /*!
   * \brief Get the kind of center convective numerical scheme for the plasma equations.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of center convective numerical scheme for the flow equations.
   */
  unsigned short GetKindCenteredTemplate(void);

  /*!
   * \brief Get the kind of upwind convective numerical scheme for the flow equations.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of upwind convective numerical scheme for the flow equations.
   */
  UPWIND GetKindUpwindFlow(void) const { return kindUpwindFlow; }

  /*!
   * \brief Get the kind of finite element convective numerical scheme for the flow equations.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of finite element convective numerical scheme for the flow equations.
   */
  unsigned short GetKindFEMFlow(void) const { return kindFEMFlow; }

  /*!
   * \brief Get the kind of shock capturing method in FEM DG solver.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of shock capturing method in FEM DG solver.
   */
  FemShockCapturingDg GetKindFEMDGShock(void) const { return kindFEMShockCapturingDG; }

  /*!
   * \brief Get the kind of matrix coloring used for the sparse Jacobian computation.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of matrix coloring used.
   */
  unsigned short GetKindMatrixColoring(void) const { return kindMatrixColoring; }

  /*!
   * \brief Get the method for limiting the spatial gradients.
   * \return Method for limiting the spatial gradients.
   */
  LIMITER GetKindSlopeLimit(void) const { return kindSlopeLimit; }

  /*!
   * \brief Get the method for limiting the spatial gradients.
   * \return Method for limiting the spatial gradients solving the flow equations.
   */
  LIMITER GetKindSlopeLimitFlow(void) const { return kindSlopeLimitFlow; }

  /*!
   * \brief Get the method for limiting the spatial gradients.
   * \return Method for limiting the spatial gradients solving the turbulent equation.
   */
  LIMITER GetKindSlopeLimitTurb(void) const { return kindSlopeLimitTurb; }

  /*!
   * \brief Get the method for limiting the spatial gradients.
   * \return Method for limiting the spatial gradients solving the species equation.
   */
  LIMITER GetKindSlopeLimitSpecies() const { return kindSlopeLimitSpecies; }

  /*!
   * \brief Get the method for limiting the spatial gradients.
   * \return Method for limiting the spatial gradients solving the adjoint turbulent equation.
   */
  LIMITER GetKindSlopeLimitAdjTurb(void) const { return kindSlopeLimitAdjTurb; }

  /*!
   * \brief Get the method for limiting the spatial gradients.
   * \return Method for limiting the spatial gradients solving the adjoint flow equation.
   */
  LIMITER GetKindSlopeLimitAdjFlow(void) const { return kindSlopeLimitAdjFlow; }

  /*!
   * \brief Value of the calibrated constant for the Lax method (center scheme).
   * \note This constant is used in coarse levels and with first order methods.
   * \return Calibrated constant for the Lax method.
   */
  su2double GetKappa1stFlow(void) const { return kappa1stFlow; }

  /*!
   * \brief Value of the calibrated constant for the JST method (center scheme).
   * \return Calibrated constant for the JST method for the flow equations.
   */
  su2double GetKappa2ndFlow(void) const { return kappa2ndFlow; }

  /*!
   * \brief Value of the calibrated constant for the JST method (center scheme).
   * \return Calibrated constant for the JST method for the flow equations.
   */
  su2double GetKappa4thFlow(void) const { return kappa4thFlow; }

  /*!
   * \brief Factor by which to multiply the dissipation contribution to Jacobians of central schemes.
   * \return The factor.
   */
  su2double GetCentJacFixFactor(void) const { return centJacFixFactor; }

  /*!
   * \brief Factor by which to multiply the dissipation contribution to Jacobians of incompressible central schemes.
   * \return The factor.
   */
  su2double GetCentIncJacFixFactor(void) const { return centIncJacFixFactor; }

  /*!
   * \brief Get the kind of integration scheme (explicit or implicit)
   *        for the adjoint flow equations.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of integration scheme for the adjoint flow equations.
   */
  unsigned short GetKindTimeIntSchemeAdjFlow(void) const { return kindTimeIntSchemeAdjFlow; }

  /*!
   * \brief Get the kind of convective numerical scheme for the adjoint flow
   *        equations (centered or upwind).
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of convective numerical scheme for the adjoint flow equations.
   */
  unsigned short GetKindConvNumSchemeAdjFlow(void) const { return kindConvNumSchemeAdjFlow; }

  /*!
   * \brief Get the kind of center convective numerical scheme for the adjoint flow equations.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of center convective numerical scheme for the adjoint flow equations.
   */
  CENTERED GetKindCenteredAdjFlow(void) const { return kindCenteredAdjFlow; }

  /*!
   * \brief Get the kind of upwind convective numerical scheme for the adjoint flow equations.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of upwind convective numerical scheme for the adjoint flow equations.
   */
  UPWIND GetKindUpwindAdjFlow(void) const { return kindUpwindAdjFlow; }

  /*!
   * \brief Value of the calibrated constant for the high order method (center scheme).
   * \return Calibrated constant for the high order center method for the adjoint flow equations.
   */
  su2double GetKappa2ndAdjFlow(void) const { return kappa2ndAdjFlow; }

  /*!
   * \brief Value of the calibrated constant for the high order method (center scheme).
   * \return Calibrated constant for the high order center method for the adjoint flow equations.
   */
  su2double GetKappa4thAdjFlow(void) const { return kappa4thAdjFlow; }

  /*!
   * \brief Value of the calibrated constant for the low order method (center scheme).
   * \return Calibrated constant for the low order center method for the adjoint flow equations.
   */
  su2double GetKappa1stAdjFlow(void) const { return kappa1stAdjFlow; }

  /*!
   * \brief Get the kind of integration scheme (implicit)
   *        for the turbulence equations.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of integration scheme for the turbulence equations.
   */
  unsigned short GetKindTimeIntSchemeTurb(void) const { return kindTimeIntSchemeTurb; }

  /*!
   * \brief Get the kind of convective numerical scheme for the turbulence
   *        equations (upwind).
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of convective numerical scheme for the turbulence equations.
   */
  unsigned short GetKindConvNumSchemeTurb(void) const { return kindConvNumSchemeTurb; }

  /*!
   * \brief Get the kind of center convective numerical scheme for the turbulence equations.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of center convective numerical scheme for the turbulence equations.
   */
  CENTERED GetKindCenteredTurb(void) const { return kindCenteredTurb; }

  /*!
   * \brief Get the kind of upwind convective numerical scheme for the turbulence equations.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of upwind convective numerical scheme for the turbulence equations.
   */
  UPWIND GetKindUpwindTurb(void) const { return kindUpwindTurb; }

  /*!
   * \brief Get the kind of integration scheme (explicit or implicit)
   *        for the adjoint turbulence equations.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of integration scheme for the adjoint turbulence equations.
   */
  unsigned short GetKindTimeIntSchemeAdjTurb(void) const { return kindTimeIntSchemeAdjTurb; }

  /*!
   * \brief Get the kind of convective numerical scheme for the adjoint turbulence
   *        equations (centered or upwind).
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of convective numerical scheme for the adjoint turbulence equations.
   */
  unsigned short GetKindConvNumSchemeAdjTurb(void) const { return kindConvNumSchemeAdjTurb; }

  /*!
   * \brief Get the kind of integration scheme (implicit)
   *        for the Species equations.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of integration scheme for the Species equations.
   */
  unsigned short GetKindTimeIntSchemeSpecies() const { return kindTimeIntSchemeSpecies; }

  /*!
   * \brief Get the kind of convective numerical scheme for the Species
   *        equations (upwind).
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of convective numerical scheme for the Species equations.
   */
  unsigned short GetKindConvNumSchemeSpecies() const { return kindConvNumSchemeSpecies; }

  /*!
   * \brief Get the kind of center convective numerical scheme for the Species equations.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of center convective numerical scheme for the Species equations.
   */
  CENTERED GetKindCenteredSpecies() const { return kindCenteredSpecies; }

  /*!
   * \brief Get the kind of upwind convective numerical scheme for the Species equations.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of upwind convective numerical scheme for the Species equations.
   */
  UPWIND GetKindUpwindSpecies() const { return kindUpwindSpecies; }

  /*!
   * \brief Returns true if bounded scalar mode is on for species transport.
   */
  bool GetBoundedSpecies() const { return (kindUpwindSpecies == UPWIND::BOUNDED_SCALAR); }

  /*!
   * \brief Returns true if bounded scalar mode is on for turbulence transport.
   */
  bool GetBoundedTurb() const { return (kindUpwindTurb == UPWIND::BOUNDED_SCALAR); }

  /*!
   * \brief Returns true if bounded scalar mode is used for any equation.
   */
  bool GetBoundedScalar() const { return GetBoundedSpecies() || GetBoundedTurb(); }

  /*!
   * \brief Get the kind of convective numerical scheme for the heat equation.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of convective numerical scheme for the heat equation.
   */
  unsigned short GetKindConvNumSchemeHeat(void) const { return kindConvNumSchemeHeat; }

  /*!
   * \brief Get the kind of center convective numerical scheme for the adjoint turbulence equations.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of center convective numerical scheme for the adjoint turbulence equations.
   */
  CENTERED GetKindCenteredAdjTurb(void) const { return kindCenteredAdjTurb; }

  /*!
   * \brief Get the kind of upwind convective numerical scheme for the adjoint turbulence equations.
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of upwind convective numerical scheme for the adjoint turbulence equations.
   */
  UPWIND GetKindUpwindAdjTurb(void) const { return kindUpwindAdjTurb; }

  /*!
   * \brief Provides information about the way in which the turbulence will be treated by the
   *        cont. adjoint method.
   * \return <code>FALSE</code> means that the adjoint turbulence equations will be used.
   */
  bool GetFrozenViscCont(void) const { return frozenViscCont; }

  /*!
   * \brief Provides information about the way in which the turbulence will be treated by the
   *        disc. adjoint method.
   * \return <code>FALSE</code> means that the adjoint turbulence equations will be used.
   */
  bool GetFrozenViscDisc(void) const { return frozenViscDisc; }

  /*!
   * \brief Provides information about using an inconsistent (primal/dual) discrete adjoint formulation
   * \return <code>FALSE</code> means that the adjoint use the same numerical methods than the primal problem.
   */
  bool GetInconsistentDisc(void) const { return inconsistentDisc; }

  /*!
   * \brief Provides information about the way in which the limiter will be treated by the
   *        disc. adjoint method.
   * \return <code>FALSE</code> means that the limiter computation is included.
   */
  bool GetFrozenLimiterDisc(void) const { return frozenLimiterDisc; }

  /*!
   * \brief Provides information about if the sharp edges are going to be removed from the sensitivity.
   * \return <code>FALSE</code> means that the sharp edges will be removed from the sensitivity.
   */
  bool GetSensRemoveSharp(void) const { return sensRemoveSharp; }

  /*!
   * \brief Get the kind of inlet boundary condition treatment (total conditions or mass flow).
   * \return Kind of inlet boundary condition.
   */
  InletType GetKindInlet(void) const { return kindInlet; }

  /*!
   * \brief Check if the inlet profile(s) are specified in an input file
   * \return True if an input file is to be used for the inlet profile(s)
   */
  bool GetInletProfileFromFile(void) const { return inletFromFile; }

  /*!
   * \brief Get name of the input file for the specified actuator disk.
   * \return Name of the input file for the specified actuator disk.
   */
  string GetActDiskFileName(void) const { return actDiskFileName; }

  /*!
   * \brief Get the tolerance used for matching two points on a specified inlet
   * \return Tolerance used for matching a point to a specified inlet
   */
  su2double GetInletProfileMatchingTolerance(void) const { return inletMatchingTol; }

  /*!
   * \brief Get the type of incompressible inlet from the list.
   * \return Kind of the incompressible inlet.
   */
  InletType GetKindIncInlet(const string& marker) const;

  /*!
   * \brief Get the total number of types in Kind_Inc_Inlet list
   * \return Total number of types in Kind_Inc_Inlet list
   */
  unsigned short GetnIncInlet(void) const { return nIncInlet; }

  /*!
   * \brief Flag for whether the local boundary normal is used as the flow direction for an incompressible pressure
   * inlet. \return <code>FALSE</code> means the prescribed flow direction is used.
   */
  bool GetInletUseNormal(void) const { return inletUseNormal; }

  /*!
   * \brief Get the type of incompressible outlet from the list.
   * \return Kind of the incompressible outlet.
   */
  IncOutletType GetKindIncOutlet(const string& marker) const;

  /*!
   * \brief Get the damping factor applied to velocity updates at incompressible pressure inlets.
   * \return Damping factor applied to velocity updates at incompressible pressure inlets.
   */
  su2double GetIncInletDamping(void) const { return incInletDamping; }

  /*!
   * \brief Get the damping factor applied to pressure updates at incompressible mass flow outlet.
   * \return Damping factor applied to pressure updates at incompressible mass flow outlet.
   */
  su2double GetIncOutletDamping(void) const { return incOutletDamping; }

  /*!
   * \brief Get the kind of mixing process for averaging quantities at the boundaries.
   * \return Kind of mixing process.
   */
  unsigned short GetKindAverageProcess(void) const { return kindAverageProcess; }

  /*!
   * \brief Get the kind of mixing process for averaging quantities at the boundaries.
   * \return Kind of mixing process.
   */
  unsigned short GetKindPerformanceAverageProcess(void) const { return kindPerformanceAverageProcess; }

  /*!
   * \brief Set the kind of mixing process for averaging quantities at the boundaries.
   * \return Kind of mixing process.
   */
  void SetKindAverageProcess(unsigned short newAverageProcess) { kindAverageProcess = newAverageProcess; }

  /*!
   * \brief Set the kind of mixing process for averaging quantities at the boundaries.
   * \return Kind of mixing process.
   */
  void SetKindPerformanceAverageProcess(unsigned short newAverageProcess) {
    kindPerformanceAverageProcess = newAverageProcess;
  }

  /*!
   * \brief Get Motion Frame Ramp option.
   * \return Ramp Motion Frame option.
   */
  bool GetRampMotionFrame(void) const { return rampMotionFrame; }

  /*!
   * \brief Get outflow ramp option.
   * \return Ramp outflow option.
   */
  bool GetRampOutflow(void) const { return rampOutlet; }

  /*!
   * \brief Get MUSCL ramp option.
   * \return Ramp MUSCL option
   */
  bool GetMUSCLRamp(void) const { return rampMUSCL; }

  /*!
   * \brief General interface for accessing ramp coefficient information
   * \return coeff for ramps
   */
  su2double GetRampCoeff(RampType rampFlag, RampCoeff coeff) const {
    if (rampFlag == RampType::GRID)
      return rampMotionFrameCoeff[coeff];
    else if (rampFlag == RampType::BOUNDARY)
      return rampOutletCoeff[coeff];
    else
      return 0;
  };

  /*!
   * \brief Set MUSCL ramp value.
   */
  void SetMUSCLRampValue(su2double rampValue) { rampMUSCLValue = rampValue; }

  /*!
   * \brief Get MUSCL ramp value.
   * \return Ramp MUSCL value
   */
  su2double GetMUSCLRampValue(void) const { return rampMUSCLValue; }

  /*!
   * \brief Get MUSCL ramp paramaters.
   * \return Ramp MUSCL kind
   */
  const CMUSCLRampParam& GetMUSCLRampParam(void) const { return rampMUSCLParam; }

  /*!
   * \brief Generic interface for setting monitor outlet values for the ramp.
   */
  void SetMonitorValue(su2double newMonVal) {
    if (rampOutletPressure)
      monitorOutletPressure = newMonVal;
    else if (rampOutletMassFlow)
      monitorOutletMassFlow = newMonVal;
  }

  /*!
   * \brief Get mixedout coefficients.
   * \return mixedout coefficient.
   */
  su2double GetMixedoutCoeff(unsigned short iCoeff) const { return mixedoutCoeff[iCoeff]; }

  /*!
   * \brief Get extra relaxation factor coefficients for the Giels BC.
   * \return mixedout coefficient.
   */
  su2double GetExtraRelFacGiles(unsigned short iCoeff) const { return extrarelfac[iCoeff]; }

  /*!
   * \brief Get mach limit for average massflow-based procedure .
   * \return mach limit.
   */
  su2double GetAverageMachLimit(void) const { return averageMachLimit; }

  /*!
   * \brief Get the kind of mixing process for averaging quantities at the boundaries.
   * \return Kind of mixing process.
   */
  unsigned short GetKindMixingPlaneInterface(void) const { return kindMixingPlaneInterface; }

  /*!
   * \brief Get the kind of turbomachinery architecture.
   * \return Kind of turbomachinery architecture.
   */
  TurbomachineryType GetKindTurboMachinery(unsigned short valIZone) const { return kindTurboMachinery[valIZone]; }

  /*!
   * \brief Get the kind of turbomachinery architecture.
   * \return Kind of turbomachinery architecture.
   */
  unsigned short GetKindSpanWise(void) const { return kindSpanWise; }

  /*!
   * \brief Verify if there is mixing plane interface specified from config file.
   * \return boolean.
   */
  bool GetBoolMixingPlaneInterface(void) const { return (nMarkerMixingPlaneInterface != 0); }

  /*!
   * \brief Verify if there is mixing plane interface specified from config file.
   * \return boolean.
   */
  bool GetBoolTurbMixingPlane(void) const { return turbMixingPlane; }

  /*!
   * \brief Verify if there is mixing plane interface specified from config file.
   * \return boolean.
   */
  bool GetSpatialFourier(void) const { return spatialFourier; }

  /*!
   * \brief number mixing plane interface specified from config file.
   * \return number of bound.
   */
  unsigned short GetnMarkerMixingPlaneInterface(void) const { return nMarkerMixingPlaneInterface; }

  /*!
   * \brief Verify if there is Turbomachinery performance option specified from config file.
   * \return boolean.
   */
  bool GetBoolTurbomachinery(void) const { return (nMarkerTurbomachinery != 0); }

  /*!
   * \brief Verify if a sliding plane for relative frame is specified from config file.
   * \return boolean.
   */
  bool GetBoolRelFrameSlidingPlane(void) const { return (relFrameSlidingPlane != 0); }

  /*!
   * \brief number Turbomachinery blades computed using the pitch information.
   * \return nBlades.
   */
  su2double GetnBlades(unsigned short valIZone) const { return nBlades[valIZone]; }

  /*!
   * \brief number Turbomachinery blades computed using the pitch information.
   * \return nBlades.
   */
  void SetnBlades(unsigned short valIZone, su2double nblades) { nBlades[valIZone] = nblades; }

  /*!
   * \brief Verify if there is any Giles Boundary Condition option specified from config file.
   * \return boolean.
   */
  bool GetBoolGiles(void) const { return (nMarkerGiles != 0); }

  /*!
   * \brief Verify if there is any Riemann Boundary Condition option specified from config file.
   * \return boolean.
   */
  bool GetBoolRiemann(void) const { return (nMarkerRiemann != 0); }

  /*!
   * \brief number Turbomachinery performance option specified from config file.
   * \return number of bound.
   */
  unsigned short GetnMarkerTurbomachinery(void) const { return nMarkerTurbomachinery; }

  /*!
   * \brief Get number of shroud markers.
   * \return number of marker shroud.
   */
  unsigned short GetnMarkerShroud(void) const { return nMarkerShroud; }

  /*!
   * \brief Get the marker shroud.
   * \return marker shroud.
   */
  string GetMarkerShroud(unsigned short marker) const { return markerShroud[marker]; }

  /*!
   * \brief number Turbomachinery performance option specified from config file.
   * \return number of bound.
   */
  unsigned short GetnMarkerTurboPerformance(void) const { return nMarkerTurboPerformance; }

  /*!
   * \brief number span-wise sections to compute 3D BC and performance for turbomachinery specified by the user.
   * \return number of span-wise sections.
   */
  unsigned short GetNSpanWiseSectionsUser(void) const { return nSpanWiseSectionsUser; }

  /*!
   * \brief number span-wise sections to compute 3D BC and performance for turbomachinery.
   * \return number of span-wise sections.
   */
  unsigned short GetnSpanWiseSections(void) const { return nSpanWiseSections; }

  /*!
   * \brief set number of maximum span-wise sections among all zones .
   */
  void SetnSpanMaxAllZones(unsigned short nSpnaMax) { nSpanMaxAllZones = nSpnaMax; }

  /*!
   * \brief number span-wise sections to compute performance for turbomachinery.
   * \return number of max span-wise sections.
   */
  unsigned short GetnSpanMaxAllZones(void) const { return nSpanMaxAllZones; }

  /*!
   * \brief set number span-wise sections to compute 3D BC and performance for turbomachinery.
   */
  void SetnSpanWiseSections(unsigned short nSpan) { nSpanWiseSections = nSpan; }

  /*!
   * \brief get number span-wise sections to compute 3D BC and performance for turbomachinery.
   */
  unsigned short GetnSpanIZones(unsigned short iZone) const { return nSpanIZones[iZone]; }

  /*!
   * \brief set number span-wise sections to compute 3D BC and performance for turbomachinery.
   */
  void SetnSpanIZones(unsigned short nSpan, unsigned short iZone) { nSpanIZones[iZone] = nSpan; }

  /*!
   * \brief get inlet bounds name for Turbomachinery performance calculation.
   * \return name of the bound.
   */
  string GetMarkerTurboPerfBoundIn(unsigned short index) const { return markerTurboBoundIn[index]; }

  /*!
   * \brief get outlet bounds name for Turbomachinery performance calculation.
   * \return name of the bound.
   */
  string GetMarkerTurboPerfBoundOut(unsigned short index) const { return markerTurboBoundOut[index]; }

  /*!
   * \brief get marker kind for Turbomachinery performance calculation.
   * \return kind index.
   */
  TurboPerfKind GetKindTurboPerf(unsigned short valIZone) const { return kindTurboPerf[valIZone]; };

  /*!
   * \brief gets interface kind for an interface marker in turbomachinery problem
   * \return interface kind
   */
  TurboInterfaceKind GetKindTurboInterface(unsigned short interfaceIndex) const {
    return kindTurboInterface[interfaceIndex];
  }

  /*!
   * \brief get outlet bounds name for Turbomachinery performance calculation.
   * \return name of the bound.
   */
  string GetMarkerPerBound(unsigned short marker) const { return markerPerBound[marker]; }

  /*!
   * \brief Get the kind of inlet boundary condition treatment (total conditions or mass flow).
   * \return Kind of inlet boundary condition.
   */
  unsigned short GetKindEngineInflow(void) const { return kindEngineInflow; }

  /*!
   * \brief Get the kind of inlet boundary condition treatment (total conditions or mass flow).
   * \return Kind of inlet boundary condition.
   */
  unsigned short GetKindActDisk(void) const { return kindActDisk; }

  /*!
   * \brief Set the kind of wall - rough or smooth.
   */
  void SetKindWall(string marker, unsigned short kindwall);

  /*!
   * \brief Get the number of sections.
   * \return Number of sections
   */
  unsigned short GetnLocationStations(void) const { return nLocationStations; }

  /*!
   * \brief Get the number of sections for computing internal volume.
   * \return Number of sections for computing internal volume.
   */
  unsigned short GetnWingStations(void) const { return nWingStations; }

  /*!
   * \brief Get the location of the waterline.
   * \return Z location of the waterline.
   */
  su2double GetGeoWaterlineLocation(void) const { return geoWaterlineLocation; }

  /*!
   * \brief Provides information about the the nodes that are going to be moved on a deformation
   *        volumetric grid deformation.
   * \return <code>TRUE</code> means that only the points on the FFD box will be moved.
   */
  bool GetHoldGridFixed(void) const { return holdGridFixed; }

  /*!
   * \author H. Kline
   * \brief Get the kind of objective function. There are several options: Drag coefficient,
   *        Lift coefficient, efficiency, etc.
   * \note The objective function will determine the boundary condition of the adjoint problem.
   * \param[in] obj
   * \return Kind of objective function.
   */
  unsigned short GetKindObjFunc(unsigned short obj = 0) const { return kindObjFunc[obj]; }

  /*!
   * \author H. Kline
   * \brief Get the weight of objective function. There are several options: Drag coefficient,
   *        Lift coefficient, efficiency, etc.
   * \note The objective function will determine the boundary condition of the adjoint problem.
   * \return Weight of objective function.
   */
  su2double GetWeightObjFunc(unsigned short obj) const { return weightObjFunc[obj]; }

  /*!
   * \author H. Kline
   * \brief Set the weight of objective function. There are several options: Drag coefficient,
   *        Lift coefficient, efficiency, etc.
   * \note The objective function will determine the boundary condition of the adjoint problem.
   * \return Weight of objective function.
   */
  void SetWeightObjFunc(unsigned short obj, su2double val) { weightObjFunc[obj] = val; }

  /*!
   * \brief Get the user expression for the custom objective function.
   */
  const string& GetCustomObjFunc() const { return customObjFunc; }

  /*!
   * \brief Get the user expressions for custom outputs.
   */
  const string& GetCustomOutputs() const { return customOutputs; }

  /*!
   * \brief Get the kind of sensitivity smoothing technique.
   * \return Kind of sensitivity smoothing technique.
   */
  unsigned short GetKindSensSmooth(void) const { return kindSensSmooth; }

  /*!
   * \brief Provides information about the time integration, and change the write in the output
   *        files information about the iteration.
   * \return The kind of time integration: Steady state, time stepping method (unsteady) or
   *         dual time stepping method (unsteady).
   */
  TimeMarching GetTimeMarching() const { return timeMarching; }

  /*!
   * \brief Provides the number of species present in the gas mixture.
   * \return The number of species present in the gas mixture.
   */
  unsigned short GetnSpecies() const { return nSpecies; }

  /*!
   * \brief Provides the gas mass fractions of the flow.
   * \return Gas Mass fractions.
   */
  const su2double* GetGasComposition(void) const { return gasComposition; }

  /*!
   * \brief Provides the gas mass fractions at the wall for supercat wall.
   * \return Supercat wall gas mass fractions.
   */
  const su2double* GetSupercatalyticWallComposition(void) const { return supercatalyticWallComposition; }

  /*!
   * \brief Provides the restart information.
   * \return Restart information, if <code>TRUE</code> then the code will use the solution as restart.
   */
  bool GetRestart(void) const { return restart; }

  /*!
   * \brief Flag for whether binary SU2 native restart files are read.
   * \return Flag for whether binary SU2 native restart files are read, if <code>TRUE</code> then the code will load
   * binary restart files.
   */
  bool GetReadBinaryRestart(void) const { return readBinaryRestart; }

  /*!
   * \brief Flag for whether restart files contain only necessary variables.
   * \return Flag <code>TRUE</code> then the code will write compact restart files.
   */
  bool GetWrtRestartCompact(void) const { return wrtRestartCompact; }

  /*!
   * \brief Flag for whether the fields of the volume and surface files (CGNS and Paraview XML) are written in
   *        double precision.
   * \return <code>TRUE</code> means that double precision is used.
   */
  bool GetVolumeOutputDoublePrecision(void) const { return volumeOutputPrecision == VolumeOutputPrecision::DOUBLE; }

  /*!
   * \brief Flag for whether restart solution files are overwritten.
   * \return Flag for overwriting. If Flag=false, iteration nr is appended to filename
   */
  bool GetWrtRestartOverwrite(void) const { return wrtRestartOverwrite; }

  /*!
   * \brief Flag for whether visualization files are overwritten.
   * \return Flag for overwriting. If Flag=false, iteration nr is appended to filename
   */
  bool GetWrtSurfaceOverwrite(void) const { return wrtSurfaceOverwrite; }

  /*!
   * \brief Flag for whether visualization files are overwritten.
   * \return Flag for overwriting. If Flag=false, iteration nr is appended to filename
   */
  bool GetWrtVolumeOverwrite(void) const { return wrtVolumeOverwrite; }

  /*!
   * \brief Get whether filenames are appended the zone number automatically (multiphysics solver).
   * \return Flag for appending zone numbers to restart and solution filenames. If Flag=true, zone numer is appended.
   */
  bool GetMultizoneAdaptFilename(void) const { return multizoneAdaptFileName; }

  /*!
   * \brief Provides the number of variables.
   * \return Number of variables.
   */
  unsigned short GetnVar(void);

  /*!
   * \brief Provides the total number of zones.
   * \return Total number of zones.
   */
  unsigned short GetnZone(void) const { return nZone; }

  /*!
   * \brief Provides the zone index the configuration belongs to.
   * \return Zone index.
   */
  unsigned short GetiZone(void) const { return iZone; }

  /*!
   * \brief For some problems like adjoint or the linearized equations it
   *          is necessary to restart the flow solution.
   * \return Flow restart information, if <code>TRUE</code> then the code will restart the flow solution.
   */

  bool GetRestartFlow(void) const { return restartFlow; }

  /*!
   * \brief Indicates whether the flow is frozen (chemistry deactivated).
   */
  bool GetFrozen(void) const { return frozen; }

  /*!
   * \brief Indicates whether electron gas is present in the gas mixture.
   */
  bool GetIonization(void) const { return ionization; }

  /*!
   * \brief Indicates whether the VT source residual is limited.
   */
  bool GetVTTransferResidualLimiting(void) const { return vtTransferResLimit; }

  /*!
   * \brief Indicates if mixture is monoatomic.
   */
  bool GetMonoatomic(void) const { return monoatomic; }

  /*!
   * \brief Indicates whether supercatalytic wall is used.
   */
  bool GetSupercatalyticWall(void) const { return supercatalyticWall; }

  /*!
   * \brief Information about computing and plotting the equivalent area distribution.
   * \return <code>TRUE</code> or <code>FALSE</code>  depending if we are computing the equivalent area.
   */
  bool GetEquivArea(void) const { return equivArea; }

  /*!
   * \brief Information about computing and plotting the equivalent area distribution.
   * \return <code>TRUE</code> or <code>FALSE</code>  depending if we are computing the equivalent area.
   */
  bool GetInvDesignCp(void) const { return invDesignCp; }

  /*!
   * \brief Information about computing and plotting the equivalent area distribution.
   * \return <code>TRUE</code> or <code>FALSE</code>  depending if we are computing the equivalent area.
   */
  bool GetInvDesignHeatFlux(void) const { return invDesignHeatFlux; }

  /*!
   * \brief Get name of the input grid.
   * \return File name of the input grid.
   */
  string GetMeshFileName(void) const {
    /*--- we keep the original Mesh_FileName  ---*/
    string meshFilename = meshFileName;

    /*--- strip the extension, only if it is .su2, .su2b or .cgns ---*/
    PrintingToolbox::TrimExtension(".su2", meshFilename);
    PrintingToolbox::TrimExtension(".su2b", meshFilename);
    PrintingToolbox::TrimExtension(".cgns", meshFilename);

    switch (GetMeshFileFormat()) {
      case EnumGrid::SU2:
      case EnumGrid::RECTANGLE:
      case EnumGrid::BOX:
        meshFilename += ".su2";
        break;
      case EnumGrid::SU2_BIN:
        meshFilename += ".su2b";
        break;
      case EnumGrid::CGNS_GRID:
        meshFilename += ".cgns";
        break;
      default:
        SU2_MPI::Error("Unrecognized mesh format specified!", CURRENT_FUNCTION);
        break;
    }

    return meshFilename;
  }

  /*!
   * \brief Get name of the output grid, this parameter is important for grid
   *        adaptation and deformation.
   * \note The returned name does not include the extension, it is the
   *       responsibility of the caller (usually a CFileWriter) to append it,
   *       consistent with GetMesh_Out_FileExtension().
   * \return File name of the output grid.
   */
  string GetMeshOutFileName(void) const {
    /*--- we keep the original Mesh_Out_FileName  ---*/
    string meshFilename = meshOutFileName;

    /*--- strip the extension, only if it is .su2, .su2b or .cgns ---*/
    PrintingToolbox::TrimExtension(".su2", meshFilename);
    PrintingToolbox::TrimExtension(".su2b", meshFilename);
    PrintingToolbox::TrimExtension(".cgns", meshFilename);

    return meshFilename;
  }

  /*!
   * \brief Get the extension (including the leading dot) associated with the
   *        current mesh output format.
   * \return Extension of the output grid file.
   */
  string GetMeshOutFileExtension(void) const {
    switch (GetMeshOutFileFormat()) {
      case EnumGrid::SU2:
        return ".su2";
      case EnumGrid::SU2_BIN:
        return ".su2b";
      default:
        SU2_MPI::Error("Unrecognized mesh_out format specified!", CURRENT_FUNCTION);
        return "";
    }
  }

  /*!
   * \brief Get the name of the file with the solution of the flow problem.
   * \return Name of the file with the solution of the flow problem.
   */
  string GetSolutionFileName(void) const {
    /*--- we keep the original Solution_FileName  ---*/
    string solutionFilename = solutionFileName;

    /*--- strip the extension, only if it is .dat or .csv ---*/
    PrintingToolbox::TrimExtension(".dat", solutionFilename);
    PrintingToolbox::TrimExtension(".csv", solutionFilename);

    /*--- return the stripped filename base, without extension. ---*/
    return solutionFilename;
  }

  /*!
   * \brief Get the name of the file with the solution of the adjoint flow problem
   *          with drag objective function.
   * \return Name of the file with the solution of the adjoint flow problem with
   *         drag objective function.
   */
  string GetSolutionAdjFileName(void) const {
    /*--- we keep the original Solution_FileName  ---*/
    string solutionAdjFilename = solutionAdjFileName;

    /*--- strip the extension, only if it is .dat or .csv ---*/
    PrintingToolbox::TrimExtension(".dat", solutionAdjFilename);
    PrintingToolbox::TrimExtension(".csv", solutionAdjFilename);

    /*--- return the stripped filename base, without extension. ---*/
    return solutionAdjFilename;
  }

  /*!
   * \brief Get the format of the input grid.
   * \return Format of the input grid.
   */
  unsigned short GetMeshFileFormat(void) const { return meshFileFormat; }

  /*!
   * \brief Get the format of the output grid.
   * \return Format of the output grid.
   */
  unsigned short GetMeshOutFileFormat(void) const { return meshOutFileFormat; }

  /*!
   * \brief Get the format of the output solution.
   * \return Format of the output solution.
   */
  TabOutput GetTabularFileFormat(void) const { return tabFileFormat; }

  /*!
   * \brief Get the output precision to be used in <ofstream>.precision(value) for history and SU2_DOT output.
   * \return Output precision.
   */
  unsigned short GetOutputPrecision(void) const { return outputPrecision; }

  /*!
   * \brief Get the format of the output solution.
   * \return Format of the output solution.
   */
  unsigned short GetActDiskJump(void) const { return actDiskJump; }

  /*!
   * \brief Get the name of the file with the convergence history of the problem.
   * \return Name of the file with convergence history of the problem.
   */
  string GetHistoryFileName(void) const {
    /*--- we keep the original Conv_FileName  ---*/
    string historyFilename = convFileName;

    /*--- strip the extension, only if it is .dat or .csv ---*/
    PrintingToolbox::TrimExtension(".dat", historyFilename);
    PrintingToolbox::TrimExtension(".csv", historyFilename);

    /*--- Multizone problems require the number of the zone to be appended. ---*/
    if (GetMultizoneProblem()) historyFilename = GetMultizoneFileName(historyFilename, GetiZone(), "");

    /*--- Append the restart iteration ---*/
    if (GetTimeDomain() && GetRestart()) {
      historyFilename = GetUnsteadyFileName(historyFilename, GetRestartIter(), "");
    }

    /*--- Add the correct file extension depending on the file format ---*/
    string histExt = ".csv";
    if (GetTabularFileFormat() == TabOutput::TAB_TECPLOT) histExt = ".dat";

    /*--- Append the extension ---*/
    historyFilename += histExt;

    return historyFilename;
  }

  /*!
   * \brief Get name of the input file for the specified inlet profile.
   * \return Name of the input file for the specified inlet profile.
   */
  string GetInletFileName(void) const {
    /*--- we keep the original inlet profile filename  ---*/
    string inletProfileFilename = inletFilename;

    /*--- strip the extension, only if it is .dat or .csv ---*/
    PrintingToolbox::TrimExtension(".dat", inletProfileFilename);
    PrintingToolbox::TrimExtension(".csv", inletProfileFilename);

    /*--- Multizone problems require the number of the zone to be appended. ---*/
    if (GetMultizoneProblem()) inletProfileFilename = GetMultizoneFileName(inletProfileFilename, GetiZone(), "");

    /*--- Modify file name for an unsteady restart ---*/
    if (GetTimeDomain() && GetRestart()) {
      inletProfileFilename = GetUnsteadyFileName(inletProfileFilename, GetRestartIter(), "");
    }
    /*--- Add the correct file extension depending on the file format ---*/
    string ext = ".dat";

    inletProfileFilename += ext;

    return inletProfileFilename;
  }

  /*!
   * \brief Get the Starting Iteration for the windowing approach
   *        in Sensitivity Analysis for period-averaged outputs, which oscillate.
   * \return
   */
  unsigned long GetStartWindowIteration(void) const { return startWindowIteration; }

  /*!
   * \brief Get Index of the window function used as weight in the cost functional
   * \return
   */
  WindowFunction GetKindWindow(void) const { return kindWindowFct; }

  /*!
   * \brief Get the name of the file with the forces breakdown of the problem.
   * \return Name of the file with forces breakdown of the problem.
   */
  string GetBreakdownFileName(void) const { return breakdownFileName; }

  /*!
   * \brief Get the name of the file with the flow variables.
   * \return Name of the file with the primitive variables.
   */
  string GetVolumeFileName(void) const { return volumeFileName; }

  /*!
   * \brief Add any numbers necessary to the filename (iteration number, zone ID ...)
   * \param[in] filename - the base filename.
   * \param[in] ext - the extension to be added.
   * \param[in] valTimeIter - the current iteration
   * \return The new filename
   */
  string GetFilename(string filename, const string& ext, int valTimeIter) const;

  /*!
   * \brief Add steady iteration number to the filename (does not overwrite previous files)
   * \param[in] filename - the base filename.
   * \param[in] inner_iter - the inner iterations
   * \param[in] outer_iter - the outer iterations
   * \return The new filename
   */
  string GetFilenameIter(const string& filenameIter, unsigned long curInnerIter, unsigned long curOuterIter) const;

  /*!
   * \brief Append the zone index to the restart or the solution files.
   * \return Name of the restart file for the flow variables.
   */
  string GetMultizoneFileName(string filename, int valIZone, const string& ext) const;

  /*!
   * \brief Append the instance index to the restart or the solution files.
   * \param[in] filename - the base filename.
   * \param[in] valIInst - the current instance.
   * \param[in] ext - the filename extension.
   * \return Name of the restart file for the flow variables.
   */
  string GetMultiInstanceFileName(string filename, int valIInst, const string& ext) const;

  /*!
   * \brief Append the instance index to the restart or the solution files.
   * \param[in] filename - the base filename.
   * \param[in] valIInst - the current instance.
   * \return Name of the restart file for the flow variables.
   */
  string GetMultiInstanceHistoryFileName(string filename, int valIInst) const;

  /*!
   * \brief Get the name of the restart file for the flow variables.
   * \return Name of the restart file for the flow variables.
   */
  string GetRestartFileName(void) const {
    /*--- we keep the original Restart_FileName  ---*/
    string restartFilename = restartFileName;

    /*--- strip the extension, only if it is .dat or .csv ---*/
    PrintingToolbox::TrimExtension(".dat", restartFilename);
    PrintingToolbox::TrimExtension(".csv", restartFilename);

    /*--- return the stripped filename base, without extension. ---*/
    return restartFilename;
  }

  /*!
   * \brief Get the name of the restart file for the adjoint variables (drag objective function).
   * \return Name of the restart file for the adjoint variables (drag objective function).
   */
  string GetRestartAdjFileName(void) const {
    /*--- we keep the original Restart_FileName  ---*/
    string restartAdjFilename = restartAdjFileName;

    /*--- strip the extension, only if it is .dat or .csv ---*/
    PrintingToolbox::TrimExtension(".dat", restartAdjFilename);
    PrintingToolbox::TrimExtension(".csv", restartAdjFilename);

    /*--- return the stripped filename base, without extension. ---*/
    return restartAdjFilename;
  }

  /*!
   * \brief Get the name of the file with the adjoint variables.
   * \return Name of the file with the adjoint variables.
   */
  string GetAdjFileName(void) const { return adjFileName; }

  /*!
   * \brief Get the name of the file with the gradient of the objective function.
   * \return Name of the file with the gradient of the objective function.
   */
  string GetObjFuncGradFileName(void) const { return objFuncGradFileName; }

  /*!
   * \brief Get the name of the file with the gradient of the objective function.
   * \return Name of the file with the gradient of the objective function.
   */
  string GetObjFuncValueFileName(void) const { return objFuncValueFileName; }

  /*!
   * \brief Get the name of the file with the surface information for the flow problem.
   * \return Name of the file with the surface information for the flow problem.
   */
  string GetSurfCoeffFileName(void) const { return surfCoeffFileName; }

  /*!
   * \brief Get the name of the file with the surface information for the adjoint problem.
   * \return Name of the file with the surface information for the adjoint problem.
   */
  string GetSurfAdjCoeffFileName(void) const { return surfAdjCoeffFileName; }

  /*!
   * \brief Get the name of the file with the surface sensitivity (discrete adjoint).
   * \return Name of the file with the surface sensitivity (discrete adjoint).
   */
  string GetSurfSensFileName(void) const { return surfSensFileName; }

  /*!
   * \brief Get the name of the file with the volume sensitivity (discrete adjoint).
   * \return Name of the file with the volume sensitivity (discrete adjoint).
   */
  string GetVolSensFileName(void) const { return volSensFileName; }

  /*!
   * \brief Append the input filename with the iteration number for an unsteady file.
   * \param[in] filename - String value of the base filename.
   * \param[in] iter - Unsteady iteration number or time instance.
   * \param[in] ext - the filename extension.
   * \return Name of the file with the iteration number for an unsteady solution file.
   */
  string GetUnsteadyFileName(string filename, int iter, const string& ext) const;

  /*!
   * \brief Append the input filename string with the appropriate objective function extension.
   * \param[in] valFilename - String value of the base filename.
   * \return Name of the file with the appropriate objective function extension.
   */
  string GetObjFuncExtension(string valFilename) const;

  /*!
   * \brief Get functional that is going to be used to evaluate the residual flow convergence.
   * \return Functional that is going to be used to evaluate the residual flow convergence.
   */
  unsigned short GetResidualFuncFlow(void) const { return residualFuncFlow; }

  /*!
   * \brief Get functional that is going to be used to evaluate the flow convergence.
   * \return Functional that is going to be used to evaluate the flow convergence.
   */
  unsigned short GetCauchyFuncFlow(void) const { return cauchyFuncFlow; }

  /*!
   * \brief Get functional that is going to be used to evaluate the adjoint flow convergence.
   * \return Functional that is going to be used to evaluate the adjoint flow convergence.
   */
  unsigned short GetCauchyFuncAdjFlow(void) const { return cauchyFuncAdjFlow; }

  /*!
   * \brief Get the number of iterations that are considered in the Cauchy convergence criteria.
   * \return Number of elements in the Cauchy criteria.
   */
  unsigned short GetCauchyElems(void) const { return cauchyElems; }

  /*!
   * \brief Get the number of iterations that are not considered in the convergence criteria.
   * \return Number of iterations before starting with the convergence criteria.
   */
  unsigned long GetStartConvIter(void) const { return startConvIter; }

  /*!
   * \brief Get the value of convergence criteria for the Cauchy method in the direct,
   *        adjoint or linearized problem.
   * \return Value of the convergence criteria.
   */
  su2double GetCauchyEps(void) const { return cauchyEps; }

  /*!
   * \brief If we are prforming an unsteady simulation, there is only
   *        one value of the time step for the complete simulation.
   * \return Value of the time step in an unsteady simulation (non dimensional).
   */
  su2double GetDeltaUnstTimeND(void) const { return deltaUnstTimeND; }

  /*!
   * \brief If we are prforming an unsteady simulation, there is only
   *        one value of the time step for the complete simulation.
   * \return Value of the time step in an unsteady simulation (non dimensional).
   */
  su2double GetTotalUnstTimeND(void) const { return totalUnstTimeND; }

  /*!
   * \brief If we are prforming an unsteady simulation, there is only
   *        one value of the time step for the complete simulation.
   * \return Value of the time step in an unsteady simulation.
   */
  su2double GetDeltaUnstTime(void) const { return deltaUnstTime; }

  /*!
   * \brief Set the value of the unsteadty time step using the CFL number.
   * \param[in] deltaUnsttimend - Value of the unsteady time step using CFL number.
   */
  void SetDeltaUnstTimeND(su2double deltaUnsttimend) { deltaUnstTimeND = deltaUnsttimend; }

  /*!
   * \brief If we are performing an unsteady simulation, this is the
   *    value of max physical time for which we run the simulation
   * \return Value of the physical time in an unsteady simulation.
   */
  su2double GetTotalUnstTime(void) const { return totalUnstTime; }

  /*!
   * \brief If we are performing an unsteady simulation, this is the
   *    value of current time.
   * \return Value of the physical time in an unsteady simulation.
   */
  su2double GetCurrentUnstTime(void) const { return currentUnstTime; }

  /*!
   * \brief Divide the rectbles and hexahedron.
   * \return <code>TRUE</code> if the elements must be divided; otherwise <code>FALSE</code>.
   */
  bool GetSubsonicEngine(void) const { return subsonicEngine; }

  /*!
   * \brief Actuator disk defined with a double surface.
   * \return <code>TRUE</code> if the elements must be divided; otherwise <code>FALSE</code>.
   */
  bool GetActDiskDoubleSurface(void) const { return actDiskDoubleSurface; }

  /*!
   * \brief Only halg of the engine is in the compputational grid.
   * \return <code>TRUE</code> if the engine is complete; otherwise <code>FALSE</code>.
   */
  bool GetEngineHalfModel(void) const { return engineHalfModel; }

  /*!
   * \brief Actuator disk defined with a double surface.
   * \return <code>TRUE</code> if the elements must be divided; otherwise <code>FALSE</code>.
   */
  bool GetActDiskSU2DEF(void) const { return actDiskSU2DEF; }

  /*!
   * \brief Value of the design variable step, we use this value in design problems.
   * \param[in] dv - Number of the design variable that we want to read.
   * \param[in] val - Value of the design variable that we want to read.
   * \return Design variable step.
   */
  su2double& GetDVValue(unsigned short dv, unsigned short val = 0) { return dvValue[dv][val]; }
  const su2double& GetDVValue(unsigned short dv, unsigned short val = 0) const { return dvValue[dv][val]; }

  /*!
   * \brief Set the value of the design variable step, we use this value in design problems.
   * \param[in] dv - Number of the design variable that we want to read.
   * \param[in] ind - value of initial deformation.
   * \param[in] val    - Value of the design variable.
   */
  void SetDVValue(unsigned short dv, unsigned short ind, su2double val) { dvValue[dv][ind] = val; }

  /*!
   * \brief Get information about the grid movement.
   * \return <code>TRUE</code> if there is a grid movement; otherwise <code>FALSE</code>.
   */
  bool GetGridMovement(void) const { return (kindGridMovement != NO_MOVEMENT) || (nKindSurfaceMovement > 0); }

  /*!
   * \brief Get information about dynamic grids.
   * \return <code>TRUE</code> if there is a grid movement; otherwise <code>FALSE</code>.
   */
  bool GetDynamicGrid(void) const { return GetGridMovement() || (deformMesh && timeDomain); }

  /*!
   * \brief Get information about the volumetric movement.
   * \return <code>TRUE</code> if there is a volumetric movement is required; otherwise <code>FALSE</code>.
   */
  bool GetVolumetricMovement(void) const;

  /*!
   * \brief Get information about deforming markers.
   * \param[in] kindMovement - Kind of surface movement.
   * \return <code>TRUE</code> at least one surface of kind_movement moving; otherwise <code>FALSE</code>.
   */
  bool GetSurfaceMovement(unsigned short kindMovement) const;

  /*!
   * \brief Set a surface movement marker.
   * \param[in] iMarker - Moving marker.
   * \param[in] kindMovement - Kind of surface movement.
   * \return <code>TRUE</code> at least one surface of kind_movement moving; otherwise <code>FALSE</code>.
   */
  void SetSurfaceMovement(unsigned short iMarker, unsigned short kindMovement);

  /*!
   * \brief Get the type of dynamic mesh motion. Each zone gets a config file.
   * \return Type of dynamic mesh motion.
   */
  unsigned short GetKindGridMovement() const { return kindGridMovement; }

  /*!
   * \brief Set the type of dynamic mesh motion.
   * \param[in] motionType - Specify motion type.
   */
  void SetKindGridMovement(unsigned short motionType) { kindGridMovement = motionType; }

  /*!
   * \brief Get the type of surface motion.
   * \param[in] iMarkerMoving -  Index of the moving marker (as specified in Marker_Moving).
   * \return Type of surface motion.
   */
  unsigned short GetKindSurfaceMovement(unsigned short iMarkerMoving) const {
    return kindSurfaceMovement[iMarkerMoving];
  }

  /*!
   * \brief Get the mach number based on the mesh velocity and freestream quantities.
   * \return Mach number based on the mesh velocity and freestream quantities.
   */
  su2double GetMachMotion(void) const { return machMotion; }

  /*!
   * \brief Get the mesh motion origin.
   * \param[in] iDim - spatial component
   * \return The mesh motion origin.
   */
  su2double GetMotionOrigin(unsigned short iDim) const { return motionOrigin[iDim]; }

  /*!
   * \brief Set the mesh motion origin.
   * \param[in] val - new value of the origin
   * \return The mesh motion origin.
   */
  void SetMotionOrigin(const su2double* val) {
    for (int iDim = 0; iDim < 3; iDim++) motionOrigin[iDim] = val[iDim];
  }

  /*!
   * \brief Get the mesh motion origin.
   * \param[in] iMarkerMoving -  Index of the moving marker (as specified in Marker_Moving)
   * \param[in] iDim - spatial component
   * \return The motion origin of the marker.
   */
  su2double GetMarkerMotionOrigin(unsigned short iMarkerMoving, unsigned short iDim) const {
    return markerMotionOrigin[3 * iMarkerMoving + iDim];
  }

  /*!
   * \brief Set the mesh motion origin.
   * \param[in] val - new value of the origin
   * \param[in] iMarkerMoving -  Index of the moving marker (as specified in Marker_Moving)
   */
  void SetMarkerMotionOrigin(const su2double* val, unsigned short iMarkerMoving) {
    for (int iDim = 0; iDim < 3; iDim++) markerMotionOrigin[3 * iMarkerMoving + iDim] = val[iDim];
  }

  /*!
   * \brief Get the translational velocity of the mesh.
   * \param[in] iDim - spatial component
   * \return Translational velocity of the mesh.
   */
  su2double GetTranslationRate(unsigned short iDim) const { return translationRate[iDim]; }

  /*!
   * \brief Set the translational velocity of the mesh.
   * \param[in] iDim - spatial component
   * \return Translational velocity of the mesh.
   */
  void SetTranslationRate(unsigned short iDim, su2double val) { translationRate[iDim] = val; }

  /*!
   * \brief Get the translational velocity of the marker.
   * \param[in] iMarkerMoving -  Index of the moving marker (as specified in Marker_Moving)
   * \param[in] iDim - spatial component
   * \return Translational velocity of the marker.
   */
  su2double GetMarkerTranslationRate(unsigned short iMarkerMoving, unsigned short iDim) const {
    return markerTranslationRate[3 * iMarkerMoving + iDim];
  }

  /*!
   * \brief Set the translation rate of the marker.
   * \param[in] iDim - spatial component
   * \param[in] val - translational velocity
   */
  void SetMarkerTranslationRate(unsigned short iMarkerMoving, unsigned short iDim, su2double val) {
    markerTranslationRate[3 * iMarkerMoving + iDim] = val;
  }

  /*!
   * \brief Get the rotation rate of the mesh.
   * \param[in] iDim - spatial component
   * \return Translational velocity of the mesh.
   */
  su2double GetRotationRate(unsigned short iDim) const { return rotationRate[iDim]; }

  /*!
   * \brief Get the rotation rate of the mesh.
   * \param[in] iDim - spatial component
   * \param[in] val - new value of the rotation rate.
   * \return Translational velocity of the mesh.
   */
  void SetRotationRate(unsigned short iDim, su2double val) { rotationRate[iDim] = val; }

  /*!
   * \brief General interface for setting the rate of motion in grid ramps
   * \param[in] ramp_flag - flag for type of ramp
   * \param[in] val - new value of rate of motion
   */
  void SetRate(su2double val) {
    if (rampRotatingFrame)
      rotationRate[2] = val;
    else if (rampTranslationFrame)
      translationRate[1] = val;
  }

  /*!
   * \brief Get the rotation rate of the marker.
   *  \param[in] iMarkerMoving -  Index of the moving marker (as specified in Marker_Moving)
   * \param[in] iDim - spatial component
   * \return Rotation velocity of the marker.
   */
  su2double GetMarkerRotationRate(unsigned short iMarkerMoving, unsigned short iDim) const {
    return markerRotationRate[3 * iMarkerMoving + iDim];
  }

  /*!
   * \brief Set the rotation rate of the marker.
   * \param[in] iMarkerMoving -  Index of the moving marker (as specified in Marker_Moving)
   * \param[in] iDim - spatial component
   * \param[in] val - Rotational velocity
   */
  void SetMarkerRotationRate(unsigned short iMarkerMoving, unsigned short iDim, su2double val) {
    markerRotationRate[3 * iMarkerMoving + iDim] = val;
  }

  /*!
   * \brief Get the pitching rate of the mesh.
   * \param[in] iDim - spatial component
   * \return Angular frequency of the mesh pitching.
   */
  su2double GetPitchingOmega(unsigned short iDim) const { return pitchingOmega[iDim]; }

  /*!
   * \brief Get pitching rate of the marker.
   * \param[in] iMarkerMoving - Index of the moving marker (as specified in Marker_Moving)
   * \param[in] iDim - spatial component
   * \return  Angular frequency of the marker pitching.
   */
  su2double GetMarkerPitchingOmega(unsigned short iMarkerMoving, unsigned short iDim) const {
    return markerPitchingOmega[3 * iMarkerMoving + iDim];
  }

  /*!
   * \brief Get the pitching amplitude of the mesh.
   * \param[in] iDim - spatial component
   * \return pitching amplitude of the mesh.
   */
  su2double GetPitchingAmpl(unsigned short iDim) const { return pitchingAmpl[iDim]; }

  /*!
   * \brief Get pitching amplitude of the marker.
   * \param[in] iMarkerMoving -  Index of the moving marker (as specified in Marker_Moving)
   * \param[in] iDim - spatial component
   * \return  pitching amplitude of the marker.
   */
  su2double GetMarkerPitchingAmpl(unsigned short iMarkerMoving, unsigned short iDim) const {
    return markerPitchingAmpl[3 * iMarkerMoving + iDim];
  }

  /*!
   * \brief Get the pitching phase of the mesh.
   * \param[in] iDim - spatial component.
   * \return pitching phase of the mesh.
   */
  su2double GetPitchingPhase(unsigned short iDim) const { return pitchingPhase[iDim]; }

  /*!
   * \brief Get pitching phase of the marker.
   * \param[in] iMarkerMoving -  Index of the moving marker (as specified in Marker_Moving) \
   * \param[in] iDim - spatial component
   * \return pitching phase of the marker.
   */
  su2double GetMarkerPitchingPhase(unsigned short iMarkerMoving, unsigned short iDim) const {
    return markerPitchingPhase[3 * iMarkerMoving + iDim];
  }

  /*!
   * \brief Get the plunging rate of the mesh.
   * \param[in] iDim - spatial component
   * \return Angular frequency of the mesh plunging.
   */
  su2double GetPlungingOmega(unsigned short iDim) const { return plungingOmega[iDim]; }

  /*!
   * \brief Get plunging rate of the marker.
   * \param[in] iMarkerMoving -  Index of the moving marker (as specified in Marker_Moving)
   * \param[in] iDim - spatial component
   * \return Angular frequency of the marker plunging.
   */
  su2double GetMarkerPlungingOmega(unsigned short iMarkerMoving, unsigned short iDim) const {
    return markerPlungingOmega[3 * iMarkerMoving + iDim];
  }

  /*!
   * \brief Get the plunging amplitude of the mesh.
   * \param[in] iDim - spatial component
   * \return Plunging amplitude of the mesh.
   */
  su2double GetPlungingAmpl(unsigned short iDim) const { return plungingAmpl[iDim]; }

  /*!
   * \brief Get plunging amplitude of the marker.
   * \param[in] iMarkerMoving -  Index of the moving marker (as specified in Marker_Moving)
   * \param[in] iDim - spatial component
   * \return Plunging amplitude of the marker.
   */
  su2double GetMarkerPlungingAmpl(unsigned short iMarkerMoving, unsigned short iDim) const {
    return markerPlungingAmpl[3 * iMarkerMoving + iDim];
  }

  /*!
   * \brief Generic interface for retrieving final value of a turbomachinery ramp
   * \return Final value of a specified ramp
   */
  su2double GetFinalValue(RampType rampFlag) const {
    if (rampFlag == RampType::GRID && rampRotatingFrame)
      return finalRotationRateZ;
    else if (rampFlag == RampType::GRID && rampTranslationFrame)
      return finalTranslationRateY;
    else if (rampFlag == RampType::BOUNDARY && rampOutletPressure)
      return finalOutletPressure;
    else if (rampFlag == RampType::BOUNDARY && rampOutletMassFlow)
      return finalOutletMassFlow;
    else
      return 0.0;
  }

  /*!
   * \brief Get the Harmonic Balance frequency pointer.
   * \return Harmonic Balance Frequency pointer.
   */
  const su2double* GetOmegaHB(void) const { return omegaHB; }

  /*!
   * \brief Get if harmonic balance source term is to be preconditioned
   * \return yes or no to harmonic balance preconditioning
   */
  bool GetHBPrecondition(void) const { return hbPrecondition; }

  /*!
   * \brief Get if we should update the motion origin.
   * \param[in] marker - Value of the marker in which we are interested.
   * \return yes or no to update motion origin.
   */
  unsigned short GetMoveMotionOrigin(unsigned short marker) const { return moveMotionOrigin[marker]; }

  /*!
   * \brief Get the minimum value of Beta for Roe-Turkel preconditioner
   * \return the minimum value of Beta for Roe-Turkel preconditioner
   */
  su2double GetminTurkelBeta() const { return minBetaRoeTurkel; }

  /*!
   * \brief Get the minimum value of Beta for Roe-Turkel preconditioner
   * \return the minimum value of Beta for Roe-Turkel preconditioner
   */
  su2double GetmaxTurkelBeta() const { return maxBetaRoeTurkel; }

  /*!
   * \brief Get information about the adibatic wall condition
   * \return <code>TRUE</code> if it is a adiabatic wall condition; otherwise <code>FALSE</code>.
   */
  bool GetAdiabaticWall(void);

  /*!
   * \brief Get information about the isothermal wall condition
   * \return <code>TRUE</code> if it is a isothermal wall condition; otherwise <code>FALSE</code>.
   */
  bool GetIsothermalWall(void);

  /*!
   * \brief Get information about the Low Mach Preconditioning
   * \return <code>TRUE</code> if we are using low Mach preconditioner; otherwise <code>FALSE</code>.
   */
  bool LowMachPreconditioning(void) const { return lowMachPrecon; }

  /*!
   * \brief Get information about the Low Mach Correction
   * \return <code>TRUE</code> if we are using low Mach correction; otherwise <code>FALSE</code>.
   */
  bool LowMachCorrection(void) const { return lowMachCorr; }

  /*!
   * \brief Get information about the poisson solver condition
   * \return <code>TRUE</code> if it is a poisson solver condition; otherwise <code>FALSE</code>.
   */
  bool GetPoissonSolver(void) const { return poissonSolver; }

  /*!
   * \brief Get information about the gravity force.
   * \return <code>TRUE</code> if it uses the gravity force; otherwise <code>FALSE</code>.
   */
  bool GetGravityForce(void) const { return gravityForce; }

  /*!
   * \brief Get information about the Vorticity Confinement.
   * \return <code>TRUE</code> if it uses Vorticity Confinement; otherwise <code>FALSE</code>.
   */
  bool GetVorticityConfinement(void) const { return vorticityConfinement; }

  /*!
   * \brief Get information about the body force.
   * \return <code>TRUE</code> if it uses a body force; otherwise <code>FALSE</code>.
   */
  bool GetBodyForce(void) const { return hasBodyForce; }

  /*!
   * \brief Get a pointer to the body force vector.
   * \return A pointer to the body force vector.
   */
  const su2double* GetBodyForceVector(void) const { return bodyForce; }

  /*!
   * \brief Get information about the streamwise periodicity (None, Pressure_Drop, Massflow).
   * \return Driving force identification.
   */
  EnumStreamwisePeriodic GetKindStreamwisePeriodic(void) const { return kindStreamwisePeriodic; }

  /*!
   * \brief Get information about the streamwise periodicity Energy equation handling.
   * \return Real periodic treatment of energy equation.
   */
  bool GetStreamwisePeriodicTemperature(void) const { return streamwisePeriodicTemperature; }

  /*!
   * \brief Get the value of the artificial periodic outlet heat.
   * \return Heat value.
   */
  su2double GetStreamwisePeriodicOutletHeat(void) const { return streamwisePeriodicOutletHeat; }

  /*!
   * \brief Get the value of the pressure delta from which body force vector is computed.
   * \return Delta Pressure for body force computation.
   */
  su2double GetStreamwisePeriodicPressureDrop(void) const { return streamwisePeriodicPressureDrop; }

  /*!
   * \brief Set the value of the pressure delta from which body force vector is computed. Necessary for Restart
   * metadata.
   */
  void SetStreamwisePeriodicPressureDrop(su2double valStreamwisePeriodicPressureDrop) {
    streamwisePeriodicPressureDrop = valStreamwisePeriodicPressureDrop;
  }

  /*!
   * \brief Get the value of the massflow from which body force vector is computed.
   * \return Massflow for body force computation.
   */
  su2double GetStreamwisePeriodicTargetMassFlow(void) const { return streamwisePeriodicTargetMassFlow; }

  /*!
   * \brief Get information about the volumetric heat source.
   * \return <code>TRUE</code> if it uses a volumetric heat source; otherwise <code>FALSE</code>.
   */
  inline bool GetHeatSource(void) const { return heatSource; }

  /*!
   * \brief Get information about the volumetric heat source.
   * \return Value of the volumetric heat source
   */
  inline su2double GetHeatSourceVal(void) const { return valHeatSource; }

  /*!
   * \brief Get the rotation angle of the volumetric heat source in axis Z.
   * \return Rotation (Z) of the volumetric heat source
   */
  inline su2double GetHeatSourceRotZ(void) const { return heatSourceRotZ; }

  /*!
   * \brief Set the rotation angle of the volumetric heat source in axis Z.
   * \param[in] rot - Rotation (Z) of the volumetric heat source
   */
  inline void SetHeatSourceRotZ(su2double rot) { heatSourceRotZ = rot; }

  /*!
   * \brief Get the position of the center of the volumetric heat source.
   * \return Pointer to the center of the ellipsoid that introduces a volumetric heat source.
   */
  inline const su2double* GetHeatSourceCenter(void) const { return hsCenter; }

  /*!
   * \brief Set the position of the center of the volumetric heat source.
   * \param[in] xCent = X position of the center of the volumetric heat source.
   * \param[in] yCent = Y position of the center of the volumetric heat source.
   * \param[in] zCent = Z position of the center of the volumetric heat source.
   */
  inline void SetHeatSourceCenter(su2double xCent, su2double yCent, su2double zCent) {
    hsCenter[0] = xCent;
    hsCenter[1] = yCent;
    hsCenter[2] = zCent;
  }

  /*!
   * \brief Get the radius of the ellipsoid that introduces a volumetric heat source.
   * \return Pointer to the radii (x, y, z) of the ellipsoid that introduces a volumetric heat source.
   */
  inline const su2double* GetHeatSourceAxes(void) const { return hsAxes; }

  /*!
   * \brief Get information about the rotational frame.
   * \return <code>TRUE</code> if there is a rotational frame; otherwise <code>FALSE</code>.
   */
  bool GetRotatingFrame(void) const { return rotatingFrame; }

  /*!
   * \brief Get information about the axisymmetric frame.
   * \return <code>TRUE</code> if there is a rotational frame; otherwise <code>FALSE</code>.
   */
  bool GetAxisymmetric(void) const { return axisymmetric; }

  /*!
   * \brief Get information about GPU support.
   * \return <code>TRUE</code> if cuda is enabled; otherwise <code>FALSE</code>.
   */
  bool GetCUDA(void) const { return enableCuda; }

  /*!
   * \brief Subtract one to the index of the finest grid (full multigrid strategy).
   * \return Change the index of the finest grid.
   */
  void SubtractFinestMesh(void) { finestMesh = finestMesh - 1; }

  /*!
   * \brief Obtain the kind of design variable.
   * \param[in] dv - Number of the design variable that we want to read.
   * \return Design variable identification.
   */
  unsigned short GetDesignVariable(unsigned short dv) const { return designVariable[dv]; }

  /*!
   * \brief Get the buffet sensor sharpness coefficient.
   * \return Sharpness coefficient for buffet sensor.
   */
  su2double GetBuffetK(void) const { return buffetK; }

  /*!
   * \brief Get the buffet sensor offset parameter.
   * \return Offset parameter for buffet sensor.
   */
  su2double GetBuffetLambda(void) const { return buffetLambda; }

  /*!
   * \brief Get the index in the config information of the marker <i>val_marker</i>.
   * \note When we read the config file, it stores the markers in a particular vector.
   * \return Index in the config information of the marker <i>val_marker</i>.
   */
  unsigned short GetMarkerCfgFileTagBound(const string& marker) const;

  /*!
   * \brief Get the name in the config information of the marker number <i>val_marker</i>.
   * \note When we read the config file, it stores the markers in a particular vector.
   * \return Name of the marker in the config information of the marker <i>val_marker</i>.
   */
  string GetMarkerCfgFileTagBound(unsigned short marker) const;

  /*!
   * \brief Get the boundary information (kind of boundary) in the config information of the marker <i>val_marker</i>.
   * \return Kind of boundary in the config information of the marker <i>val_marker</i>.
   */
  unsigned short GetMarkerCfgFileKindBC(const string& marker) const;

  /*!
   * \brief Get the monitoring information from the config definition for the marker <i>val_marker</i>.
   * \return Monitoring information of the boundary in the config information for the marker <i>val_marker</i>.
   */
  unsigned short GetMarkerCfgFileMonitoring(const string& marker) const;

  /*!
   * \brief Get the monitoring information from the config definition for the marker <i>val_marker</i>.
   * \return Monitoring information of the boundary in the config information for the marker <i>val_marker</i>.
   */
  unsigned short GetMarkerCfgFileGeoEval(const string& marker) const;

  /*!
   * \brief Get the monitoring information from the config definition for the marker <i>val_marker</i>.
   * \return Monitoring information of the boundary in the config information for the marker <i>val_marker</i>.
   */
  unsigned short GetMarkerCfgFileDesigning(const string& marker) const;

  /*!
   * \brief Get the plotting information from the config definition for the marker <i>val_marker</i>.
   * \return Plotting information of the boundary in the config information for the marker <i>val_marker</i>.
   */
  unsigned short GetMarkerCfgFilePlotting(const string& marker) const;

  /*!
   * \brief Get the plotting information from the config definition for the marker <i>val_marker</i>.
   * \return Plotting information of the boundary in the config information for the marker <i>val_marker</i>.
   */
  unsigned short GetMarkerCfgFileAnalyze(const string& marker) const;

  /*!
   * \brief Get the multi-physics interface information from the config definition for the marker <i>val_marker</i>.
   * \return Plotting information of the boundary in the config information for the marker <i>val_marker</i>.
   */
  unsigned short GetMarkerCfgFileZoneInterface(const string& marker) const;

  /*!
   * \brief Get the TurboPerformance information from the config definition for the marker <i>val_marker</i>.
   * \return TurboPerformance information of the boundary in the config information for the marker <i>val_marker</i>.
   */
  unsigned short GetMarkerCfgFileTurbomachinery(const string& marker) const;

  /*!
   * \brief Get the TurboPerformance flag information from the config definition for the marker <i>val_marker</i>.
   * \return TurboPerformance flag information of the boundary in the config information for the marker
   * <i>val_marker</i>.
   */
  unsigned short GetMarkerCfgFileTurbomachineryFlag(const string& marker) const;

  /*!
   * \brief Get the MixingPlane interface information from the config definition for the marker <i>val_marker</i>.
   * \return Plotting information of the boundary in the config information for the marker <i>val_marker</i>.
   */
  unsigned short GetMarkerCfgFileMixingPlaneInterface(const string& marker) const;

  /*!
   * \brief Get the Giles boundary information from the config definition for the marker <i>val_marker</i>.
   * \return Plotting information of the boundary in the config information for the marker <i>val_marker</i>.
   */
  unsigned short GetMarkerCfgFileGiles(const string& marker) const;

  /*!
   * \brief Get the DV information from the config definition for the marker <i>val_marker</i>.
   * \return DV information of the boundary in the config information for the marker <i>val_marker</i>.
   */
  unsigned short GetMarkerCfgFileDV(const string& marker) const;

  /*!
   * \brief Get the motion information from the config definition for the marker <i>val_marker</i>.
   * \return Motion information of the boundary in the config information for the marker <i>val_marker</i>.
   */
  unsigned short GetMarkerCfgFileMoving(const string& marker) const;

  /*!
   * \brief Get the gradient boundary information from the config definition for the marker <i>val_marker</i>.
   * \return Gradient boundary information of the boundary in the config information for the marker <i>val_marker</i>.
   */
  unsigned short GetMarkerCfgFileSobolevBC(const string& marker) const;

  /*!
   * \brief Get the DEFORM_MESH information from the config definition for the marker <i>val_marker</i>.
   * \return DEFORM_MESH information of the boundary in the config information for the marker <i>val_marker</i>.
   */
  unsigned short GetMarkerCfgFileDeformMesh(const string& marker) const;

  /*!
   * \brief Get the DEFORM_MESH_SYM_PLANE information from the config definition for the marker <i>val_marker</i>.
   * \return DEFORM_MESH_SYM_PLANE information of the boundary in the config information for the marker
   * <i>val_marker</i>.
   */
  unsigned short GetMarkerCfgFileDeformMeshSymPlane(const string& marker) const;

  /*!
   * \brief Get the DEFORM_MESH_INTERNAL information from the config definition for the marker <i>val_marker</i>.
   * \return DEFORM_MESH_INTERNAL information of the boundary in the config information for the marker
   * <i>val_marker</i>.
   */
  unsigned short GetMarkerCfgFileDeformMeshInternal(const string& marker) const;

  /*!
   * \brief Get the Fluid_Load information from the config definition for the marker <i>val_marker</i>.
   * \return Fluid_Load information of the boundary in the config information for the marker <i>val_marker</i>.
   */
  unsigned short GetMarkerCfgFileFluidLoad(const string& marker) const;

  /*!
   * \brief Get the Python customization information from the config definition for the marker <i>val_marker</i>.
   * \return Python customization information of the boundary in the config information for the marker
   * <i>val_marker</i>.
   */
  unsigned short GetMarkerCfgFilePyCustom(const string& marker) const;

  /*!
   * \brief Get the periodic information from the config definition of the marker <i>val_marker</i>.
   * \return Periodic information of the boundary in the config information of the marker <i>val_marker</i>.
   */
  unsigned short GetMarkerCfgFilePerBound(const string& marker) const;

  /*!
   * \brief  Get the name of the marker <i>val_marker</i>.
   * \return The interface which owns that marker <i>val_marker</i>.
   */
  unsigned short GetMarkerZoneInterface(const string& marker) const;

  /*!
   * \brief  Get the name of the marker <i>val_iMarker</i>.
   * \return The name of the marker in the interface
   */
  string GetMarkerTagZoneInterface(unsigned short iMarker) const { return markerZoneInterface[iMarker]; }

  /*!
   * \brief  Get the number of markers in the multizone interface.
   * \return The number markers in the multizone interface
   */
  unsigned short GetnMarkerZoneInterface(void) const { return nMarkerZoneInterface; }

  /*!
   * \brief Determines whether a marker with index iMarker is a solid boundary.
   * \param iMarker
   * \return <TRUE> it marker with index iMarker is a solid boundary.
   */
  bool GetSolidWall(unsigned short iMarker) const;

  /*!
   * \brief Determines whether a marker with index iMarker is a viscous no-slip boundary.
   * \param iMarker
   * \return <TRUE> it marker with index iMarker is a viscous no-slip boundary.
   */
  bool GetViscousWall(unsigned short iMarker) const;

  /*!
   * \brief Determines whether a marker with index iMarker is a catalytic boundary.
   * \param iMarker
   * \return <TRUE> it marker with index iMarker is a catalytic boundary.
   */
  bool GetCatalyticWall(unsigned short iMarker) const;

  /*!
   * \brief Determines if problem is adjoint.
   * \return true if Adjoint.
   */
  bool GetContinuousAdjoint(void) const { return continuousAdjoint; }

  /*!
   * \brief Determines if problem is viscous.
   * \return true if Viscous.
   */
  bool GetViscous(void) const { return viscous; }

  /*!
   * \brief Determines if problem has catalytic walls.
   * \return true if catalytic walls are present.
   */
  bool GetCatalytic(void) const { return nWallCatalytic > 0; }

  /*!
   * \brief Provides the index of the solution in the container.
   * \param[in] eqsystem - Equation that is being solved.
   * \return Index on the solution container.
   */
  unsigned short GetContainerPosition(unsigned short eqsystem);

  /*!
   * \brief Value of the minimum residual value (log10 scale).
   * \return Value of the minimum residual value (log10 scale).
   */
  su2double GetMinLogResidual(void) const { return minLogResidual; }

  /*!
   * \brief Evaluation frequency for Engine and Actuator disk markers.
   * \return Value Evaluation frequency .
   */
  unsigned long GetBcEvalFreq(void) const { return bcEvalFreq; }

  /*!
   * \brief Value of the damping factor for the engine inlet bc.
   * \return Value of the damping factor.
   */
  su2double GetDampEngineInflow(void) const { return dampEngineInflow; }

  /*!
   * \brief Value of the damping factor for the engine exhaust inlet bc.
   * \return Value of the damping factor.
   */
  su2double GetDampEngineExhaust(void) const { return dampEngineExhaust; }

  /*!
   * \brief Value of the damping factor for the residual restriction.
   * \return Value of the damping factor.
   */
  su2double GetDampResRestric(void) const { return dampResRestric; }

  /*!
   * \brief Set the damping factor for the residual restriction (used by adaptive MG damping).
   * \param[in] val - New damping factor value.
   */
  void SetDampResRestric(su2double val) { dampResRestric = val; }

  /*!
   * \brief Value of the damping factor for the correction prolongation.
   * \return Value of the damping factor.
   */
  su2double GetDampCorrecProlong(void) const { return dampCorrecProlong; }

  /*!
   * \brief Set the damping factor for the correction prolongation (used by adaptive MG damping).
   * \param[in] val - New damping factor value.
   */
  void SetDampCorrecProlong(su2double val) { dampCorrecProlong = val; }

  /*!
   * \brief Value of the position of the Near Field (y coordinate for 2D, and z coordinate for 3D).
   * \return Value of the Near Field position.
   */
  su2double GetPositionPlane(void) const { return positionPlane; }

  /*!
   * \brief Value of the weight of the drag coefficient in the Sonic Boom optimization.
   * \return Value of the weight of the drag coefficient in the Sonic Boom optimization.
   */
  su2double GetWeightCd(void) const { return weightCd; }

  /*!
   * \brief Value of the damping factor for the Thrust BC (actuator disk).
   * \return Value of the damping factor.
   */
  void SetdNetThrustDBCThrust(su2double dnetthrustDbcthrust);

  /*!
   * \brief Value of the azimuthal line to fix due to a misalignments of the nearfield.
   * \return Azimuthal line to fix due to a misalignments of the nearfield.
   */
  su2double GetFixAzimuthalLine(void) const { return fixAzimuthalLine; }

  /*!
   * \brief Value of the weight of the CD, CL, CM optimization.
   * \return Value of the weight of the CD, CL, CM optimization.
   */
  su2double GetdCDDCL(void) const { return dCDDCL; }

  /*!
   * \brief Value of the weight of the CD, CL, CM optimization.
   * \return Value of the weight of the CD, CL, CM optimization.
   */
  void SetdCDDCL(su2double dcdDcl) { dCDDCL = dcdDcl; }

  /*!
   * \brief Value of the weight of the CD, CL, CM optimization.
   * \return Value of the weight of the CD, CL, CM optimization.
   */
  su2double GetdCMxDCL(void) const { return dCMxDCL; }

  /*!
   * \brief Value of the weight of the CD, CL, CM optimization.
   * \return Value of the weight of the CD, CL, CM optimization.
   */
  void SetdCMxDCL(su2double dcmxDcl) { dCMxDCL = dcmxDcl; }

  /*!
   * \brief Value of the weight of the CD, CL, CM optimization.
   * \return Value of the weight of the CD, CL, CM optimization.
   */
  su2double GetdCMyDCL(void) const { return dCMyDCL; }

  /*!
   * \brief Value of the weight of the CD, CL, CM optimization.
   * \return Value of the weight of the CD, CL, CM optimization.
   */
  void SetdCMyDCL(su2double dcmyDcl) { dCMyDCL = dcmyDcl; }

  /*!
   * \brief Value of the weight of the CD, CL, CM optimization.
   * \return Value of the weight of the CD, CL, CM optimization.
   */
  su2double GetdCMzDCL(void) const { return dCMzDCL; }

  /*!
   * \brief Value of the weight of the CD, CL, CM optimization.
   * \return Value of the weight of the CD, CL, CM optimization.
   */
  void SetdCMzDCL(su2double dcmzDcl) { dCMzDCL = dcmzDcl; }

  /*!
   * \brief Value of the weight of the CD, CL, CM optimization.
   * \return Value of the weight of the CD, CL, CM optimization.
   */
  void SetdCLDAlpha(su2double dclDalpha) { dCLDAlpha = dclDalpha; }

  /*!
   * \brief Value of the weight of the CD, CL, CM optimization.
   * \return Value of the weight of the CD, CL, CM optimization.
   */
  su2double GetCLTarget(void) const { return clTarget; }

  /*!
   * \brief Set the global parameters of each simulation for each runtime system.
   * \param[in] solver - Solver of the simulation.
   * \param[in] system - Runtime system that we are solving.
   */
  void SetGlobalParam(MainSolver solver, unsigned short system);

  /*!
   * \brief Center of rotation for a rotational periodic boundary.
   */
  const su2double* GetPeriodicRotCenter(const string& marker) const;

  /*!
   * \brief Angles of rotation for a rotational periodic boundary.
   */
  const su2double* GetPeriodicRotAngles(const string& marker) const;

  /*!
   * \brief Translation vector for a translational periodic boundary.
   */
  const su2double* GetPeriodicTranslation(const string& marker) const;

  /*!
   * \brief Get the translation vector for a periodic transformation.
   * \param[in] index - Index corresponding to the periodic transformation.
   * \return The translation vector.
   */
  const su2double* GetPeriodicTranslation(unsigned short index) const { return periodicTranslation[index]; }

  /*!
   * \brief Get the rotationally periodic donor marker for boundary <i>val_marker</i>.
   * \return Periodic donor marker from the config information for the marker <i>val_marker</i>.
   */
  unsigned short GetMarkerPeriodicDonor(const string& marker) const;

  /*!
   * \brief Get the origin of the actuator disk.
   */
  su2double GetActDiskNetThrust(const string& marker) const;

  /*!
   * \brief Get the origin of the actuator disk.
   */
  su2double GetActDiskPower(const string& marker) const;

  /*!
   * \brief Get the origin of the actuator disk.
   */
  su2double GetActDiskMassFlow(const string& marker) const;

  /*!
   * \brief Get the origin of the actuator disk.
   */
  su2double GetActDiskMach(const string& marker) const;

  /*!
   * \brief Get the origin of the actuator disk.
   */
  su2double GetActDiskForce(const string& marker) const;

  /*!
   * \brief Get the origin of the actuator disk.
   */
  su2double GetActDiskBCThrust(const string& marker) const;

  /*!
   * \brief Get the origin of the actuator disk.
   */
  su2double GetActDiskBCThrustOld(const string& marker) const;

  /*!
   * \brief Get the tip radius of th actuator disk.
   */
  su2double GetActDiskArea(const string& marker) const;

  /*!
   * \brief Get the tip radius of th actuator disk.
   */
  su2double GetActDiskReverseMassFlow(const string& marker) const;

  /*!
   * \brief Get the thrust corffient of the actuator disk.
   */
  su2double GetActDiskPressJump(const string& marker, unsigned short valValue) const;

  /*!
   * \brief Get the thrust corffient of the actuator disk.
   */
  su2double GetActDiskTempJump(const string& marker, unsigned short valValue) const;

  /*!
   * \brief Get the rev / min of the actuator disk.
   */
  su2double GetActDiskOmega(const string& marker, unsigned short valValue) const;

  /*!
   * \brief Get the Center of the actuator disk with BEM.
   */
  su2double GetActDiskBemCG(unsigned short iDim, string marker, unsigned short valValue) const;

  /*!
   * \brief Get the axis of the actuator disk with BEM.
   */
  su2double GetActDiskBemAxis(unsigned short iDim, string marker, unsigned short valValue) const;

  /*!
   * \brief Get the frequency of updating the actuator disk with BEM.
   */
  const unsigned short& GetActDiskBemFrequency(void) const { return actDiskBemFrequency; }

  /*!
   * \brief Get the blade angle of the propeller.
   */
  su2double GetBEMBladeAngle(void) const { return bemBladeAngle; }

  /*!
   * \brief Get the filename of the propeller.
   */
  const string& GetBEMPropFilename(void) const { return bemPropFilename; }

  /*!
   * \brief Get Actuator Disk Outlet for boundary <i>val_marker</i> (actuator disk inlet).
   * \return Actuator Disk Outlet from the config information for the marker <i>val_marker</i>.
   */
  unsigned short GetMarkerCfgFileActDiskOutlet(const string& marker) const;

  /*!
   * \brief Get Actuator Disk Outlet for boundary <i>val_marker</i> (actuator disk inlet).
   * \return Actuator Disk Outlet from the config information for the marker <i>val_marker</i>.
   */
  unsigned short GetMarkerCfgFileEngineExhaust(const string& marker) const;

  /*!
   * \brief Get the internal index for a moving boundary <i>val_marker</i>.
   * \return Internal index for a moving boundary <i>val_marker</i>.
   */
  unsigned short GetMarkerMoving(const string& marker) const;

  /*!
   * \brief Get a bool for whether a marker is moving. <i>val_marker</i>.
   * \param[in] marker - Name of the marker to test.
   * \return True if the marker is a moving boundary <i>val_marker</i>.
   */
  inline bool GetMarkerMovingBool(const string& marker) const { return GetMarkerMoving(marker) < nMarkerMoving; }

  /*!
   * \brief Get the internal index for a DEFORM_MESH boundary <i>val_marker</i>.
   * \return Internal index for a DEFORM_MESH boundary <i>val_marker</i>.
   */
  unsigned short GetMarkerDeformMesh(const string& marker) const;

  /*!
   * \brief Get the internal index for a DEFORM_MESH_SYM_PLANE boundary <i>val_marker</i>.
   * \return Internal index for a DEFORM_MESH_SYM_PLANE boundary <i>val_marker</i>.
   */
  unsigned short GetMarkerDeformMeshSymPlane(const string& marker) const;

  /*!
   * \brief Get the internal index for a DEFORM_MESH_SYM_PLANE boundary <i>val_marker</i>.
   * \return Internal index for a DEFORM_MESH_SYM_PLANE boundary <i>val_marker</i>.
   */
  unsigned short GetMarkerDeformMeshInternal(const string& marker) const;

  /*!
   * \brief Get a bool for whether the marker is deformed. <i>val_marker</i>.
   * \param[in] marker - Name of the marker to test.
   * \return True if the marker is a deforming boundary <i>val_marker</i>.
   */
  inline bool GetMarkerDeformMeshBool(const string& marker) const {
    return GetMarkerDeformMesh(marker) < nMarkerDeformMesh ||
           GetMarkerDeformMeshSymPlane(marker) < nMarkerDeformMeshSymPlane;
  }

  /*!
   * \brief Get the internal index for a Fluid_Load boundary <i>val_marker</i>.
   * \return Internal index for a Fluid_Load boundary <i>val_marker</i>.
   */
  unsigned short GetMarkerFluidLoad(const string& marker) const;

  /*!
   * \brief Get the internal index for a gradient boundary condition <i>val_marker</i>.
   * \return Internal index for a gradient boundary  condition <i>val_marker</i>.
   */
  unsigned short GetMarkerSobolevBC(const string& marker) const;

  /*!
   * \brief Get the name of the surface defined in the geometry file.
   * \param[in] marker - Value of the marker in which we are interested.
   * \return Name that is in the geometry file for the surface that
   *         has the marker <i>val_marker</i>.
   */
  string GetMarkerMovingTagBound(unsigned short marker) const { return markerMoving[marker]; }

  /*!
   * \brief Get the name of the DEFORM_MESH boundary defined in the geometry file.
   * \param[in] marker - Value of the marker in which we are interested.
   * \return Name that is in the geometry file for the surface that
   *         has the marker <i>val_marker</i>.
   */
  string GetMarkerDeformMeshTagBound(unsigned short marker) const { return markerDeformMesh[marker]; }

  /*!
   * \brief Get the name of the DEFORM_MESH_SYM_PLANE boundary defined in the geometry file.
   * \param[in] marker - Value of the marker in which we are interested.
   * \return Name that is in the geometry file for the surface that
   *         has the marker <i>val_marker</i>.
   */
  string GetMarkerDeformMeshSymPlaneTagBound(unsigned short marker) const { return markerDeformMeshSymPlane[marker]; }

  /*!
   * \brief Get the name of the Fluid_Load boundary defined in the geometry file.
   * \param[in] marker - Value of the marker in which we are interested.
   * \return Name that is in the geometry file for the surface that
   *         has the marker <i>val_marker</i>.
   */
  string GetMarkerFluidLoadTagBound(unsigned short marker) const { return markerFluidLoad[marker]; }

  /*!
   * \brief Get the name of the surface defined in the geometry file.
   * \param[in] marker - Value of the marker in which we are interested.
   * \return Name that is in the geometry file for the surface that
   *         has the marker <i>val_marker</i>.
   */
  string GetMarkerPyCustomTagBound(unsigned short marker) const { return markerPyCustom[marker]; }

  /*!
   * \brief Get the name of the surface defined in the geometry file.
   * \param[in] marker - Value of the marker in which we are interested.
   * \return Name that is in the geometry file for the surface that
   *         has the marker <i>val_marker</i>.
   */
  string GetMarkerAnalyzeTagBound(unsigned short marker) const { return markerAnalyze[marker]; }

  /*!
   * \brief Get the total temperature at a nacelle boundary.
   * \param[in] valMarker - Index corresponding to the inlet boundary.
   * \return The total temperature.
   */
  su2double GetExhaustTemperatureTarget(const string& valMarker) const;

  /*!
   * \brief Get the total temperature at an inlet boundary.
   * \param[in] valMarker - Index corresponding to the inlet boundary.
   * \return The total temperature.
   */
  su2double GetInletTtotal(const string& valMarker) const;

  /*!
   * \brief Get the temperature at a supersonic inlet boundary.
   * \param[in] valMarker - Index corresponding to the inlet boundary.
   * \return The inlet density.
   */
  su2double GetInletTemperature(const string& valMarker) const;

  /*!
   * \brief Get the pressure at a supersonic inlet boundary.
   * \param[in] valMarker - Index corresponding to the inlet boundary.
   * \return The inlet pressure.
   */
  su2double GetInletPressure(const string& valMarker) const;

  /*!
   * \brief Get the velocity vector at a supersonic inlet boundary.
   * \param[in] valMarker - Index corresponding to the inlet boundary.
   * \return The inlet velocity vector.
   */
  const su2double* GetInletVelocity(const string& valMarker) const;

  /*!
   * \brief Get the mass fraction vector for a NEMO inlet boundary.
   * \param[in] val_index - Index corresponding to the inlet boundary.
   * \return The inlet velocity vector.
   */
  const su2double* GetInletMassFrac() const { return inletMassFrac; }

  /*!
   * \brief Get the Tve value for a NEMO inlet boundary.
   * \param[in] val_index - Index corresponding to the inlet boundary.
   * \return The inlet velocity vector.
   */
  su2double GetInletTemperatureVe() const { return inletTemperatureVe; }

  /*!
   * \brief Get the total pressure at an inlet boundary.
   * \param[in] valMarker - Index corresponding to the inlet boundary.
   * \return The total pressure.
   */
  su2double GetInletPtotal(const string& valMarker) const;

  /*!
   * \brief Set the total pressure at an inlet boundary.
   * \param[in] pressure - Pressure value at the inlet boundary.
   * \param[in] val_index - Index corresponding to the inlet boundary.
   */
  void SetInletPtotal(su2double pressure, const string& marker);

  /*!
   * \brief Get the species values at an inlet boundary
   * \param[in] valMarker - Index corresponding to the inlet boundary.
   * \return The inlet species values.
   */
  const su2double* GetInletSpeciesVal(const string& valMarker) const;

  /*!
   * \brief Get the species value at a wall boundary for a specific species
   * \param[in] marker - Marker tag corresponding to the wall boundary.
   * \param[in] iSpecies - Species index.
   * \return The wall species value (flux or Dirichlet value).
   */
  su2double GetWallSpeciesVal(const string& marker, unsigned short iSpecies) const;

  /*!
   * \brief Get the species boundary condition type at a wall boundary for a specific species
   * \param[in] marker - Marker tag corresponding to the wall boundary.
   * \param[in] iSpecies - Species index.
   * \return The wall species type (FLUX or VALUE).
   */
  WallSpeciesType GetWallSpeciesType(const string& marker, unsigned short iSpecies) const;

  /*!
   * \brief Get the turbulent properties values at an inlet boundary
   * \param[in] valMarker - Index corresponding to the inlet boundary.
   * \return The inlet turbulent values.
   */
  const su2double* GetInletTurbVal(const string& valMarker) const;

  /*!
   * \brief Get the total pressure at an nacelle boundary.
   * \param[in] valMarker - Index corresponding to the inlet boundary.
   * \return The total pressure.
   */
  su2double GetExhaustPressureTarget(const string& valMarker) const;

  /*!
   * \brief Value of the CFL reduction in turbulence problems.
   * \return Value of the CFL reduction in turbulence problems.
   */
  su2double GetCFLRedCoeffTurb(void) const { return cflRedCoeffTurb; }

  /*!
   * \brief Value of the CFL reduction in species problems.
   * \return Value of the CFL reduction in species problems.
   */
  su2double GetCFLRedCoeffSpecies() const { return cflRedCoeffSpecies; }

  /*!
   * \brief Get the flow direction unit vector at an inlet boundary.
   * \param[in] valMarker - Index corresponding to the inlet boundary.
   * \return The flow direction vector.
   */
  const su2double* GetInletFlowDir(const string& valMarker) const;

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] valMarker - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetOutletPressure(const string& valMarker) const;

  /*!
   * \brief Set the back pressure (static) at an outlet boundary.
   * \param[in] pressure - Pressure value at the outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   */
  void SetOutletPressure(su2double pressure, const string& marker);

  /*!
   * \brief Get the var 1 at Riemann boundary.
   * \param[in] marker - Index corresponding to the Riemann boundary.
   * \return The var1
   */
  su2double GetRiemannVar1(const string& marker) const;

  /*!
   * \brief Get the var 2 at Riemann boundary.
   * \param[in] marker - Index corresponding to the Riemann boundary.
   * \return The var2
   */
  su2double GetRiemannVar2(const string& marker) const;

  /*!
   * \brief Get the Flowdir at Riemann boundary.
   * \param[in] marker - Index corresponding to the Riemann boundary.
   * \return The Flowdir
   */
  const su2double* GetRiemannFlowDir(const string& marker) const;

  /*!
   * \brief Get Kind Data of Riemann boundary.
   * \param[in] marker - Index corresponding to the Riemann boundary.
   * \return Kind data
   */
  unsigned short GetKindDataRiemann(const string& marker) const;

  /*!
   * \brief Get the var 1 for the Giels BC.
   * \param[in] marker - Index corresponding to the Giles BC.
   * \return The var1
   */
  su2double GetGilesVar1(const string& marker) const;

  /*!
   * \brief Get the var 2 for the Giles boundary.
   * \param[in] marker - Index corresponding to the Giles BC.
   * \return The var2
   */
  su2double GetGilesVar2(const string& marker) const;

  /*!
   * \brief Get the Flowdir for the Giles BC.
   * \param[in] marker - Index corresponding to the Giles BC.
   * \return The Flowdir
   */
  const su2double* GetGilesFlowDir(const string& marker) const;

  /*!
   * \brief Get Kind Data for the Giles BC.
   * \param[in] marker - Index corresponding to the Giles BC.
   * \return Kind data
   */
  unsigned short GetKindDataGiles(const string& marker) const;

  /*!
   * \brief Set the var 1 for Giles BC.
   * \param[in] marker - Index corresponding to the Giles BC.
   */
  void SetGilesVar1(su2double newVar1, const string& marker);

  /*!
   * \brief Get the relax factor for the average component for the Giles BC.
   * \param[in] marker - Index corresponding to the Giles BC.
   * \return The relax factor for the average component
   */
  su2double GetGilesRelaxFactorAverage(const string& marker) const;

  /*!
   * \brief Get the relax factor for the fourier component for the Giles BC.
   * \param[in] marker - Index corresponding to the Giles BC.
   * \return The relax factor for the fourier component
   */
  su2double GetGilesRelaxFactorFourier(const string& marker) const;

  /*!
   * \brief Get the outlet pressure imposed as BC for internal flow.
   * \return outlet pressure
   */
  su2double GetPressureOutBC() const;

  /*!
   * \brief Set the outlet pressure imposed as BC for internal flow.
   * \param[in] val_temp - New value of the outlet pressure.
   */
  void SetPressureOutBC(su2double press);

  /*!
   * \brief Get the inlet velocity or pressure imposed for incompressible flow.
   * \return inlet velocity or pressure
   */
  su2double GetIncInletBC() const;

  /*!
   * \brief Set the inlet velocity or pressure imposed as BC for incompressible flow.
   * \param[in] in - New value of the inlet velocity or pressure.
   */
  void SetIncInletBC(su2double in);

  /*!
   * \brief Get the inlet temperature imposed as BC for incompressible flow.
   * \return inlet temperature
   */
  su2double GetIncTemperatureBC() const;

  /*!
   * \brief Set the inlet temperature imposed as BC for incompressible flow.
   * \param[in] temperature - New value of the inlet temperature.
   */
  void SetIncTemperatureBC(su2double temperature);

  /*!
   * \brief Get the outlet pressure imposed as BC for incompressible flow.
   * \return outlet pressure
   */
  su2double GetIncPressureOutBC() const;

  /*!
   * \brief Set the outlet pressure imposed as BC for incompressible flow.
   * \param[in] pressure - New value of the outlet pressure.
   */
  void SetIncPressureOutBC(su2double pressure);

  /*!
   * \brief Get the inlet total pressure imposed as BC for internal flow.
   * \return inlet total pressure
   */
  su2double GetTotalPressureInBC() const;

  /*!
   * \brief Get the inlet total temperature imposed as BC for internal flow.
   * \return inlet total temperature
   */
  su2double GetTotalTemperatureInBC() const;

  /*!
   * \brief Set the inlet total temperature imposed as BC for internal flow.
   * \param[in] temp - New value of the total temperature.
   */
  void SetTotalTemperatureInBC(su2double temp);

  /*!
   * \brief Get the inlet flow angle imposed as BC for internal flow.
   * \return inlet flow angle
   */
  su2double GetFlowAngleInBC() const;

  /*!
   * \brief Get the wall temperature (static) at an isothermal boundary.
   * \param[in] valMarker - Index corresponding to the isothermal boundary.
   * \return The wall temperature.
   */
  su2double GetIsothermalTemperature(const string& valMarker) const;

  /*!
   * \brief Get the wall heat flux on a constant heat flux boundary.
   * \param[in] valMarker - Index corresponding to the constant heat flux boundary.
   * \return The heat flux.
   */
  su2double GetWallHeatFlux(const string& valMarker) const;

  /*!
   * \brief Get the heat transfer coefficient on a heat transfer boundary.
   * \param[in] valMarker - Index corresponding to the heat transfer boundary.
   * \return The heat transfer coefficient.
   */
  su2double GetWallHeatTransferCoefficient(const string& valMarker) const;

  /*!
   * \brief Get the temperature at inifinty on a heat transfer boundary.
   * \param[in] valMarker - Index corresponding to the heat transfer boundary.
   * \return The temperature at infinity.
   */
  su2double GetWallHeatTransferTemperature(const string& valMarker) const;

  /*!
   * \brief Get the wall function treatment for the given boundary marker.
   * \param[in] marker - String of the viscous wall marker.
   * \return The type of wall function treatment.
   */
  WallFunctions GetWallFunctionTreatment(const string& marker) const;

  /*!
   * \brief Get the additional integer info for the wall function treatment
            for the given boundary marker.
   * \param[in] marker - String of the viscous wall marker.
   * \return Pointer to the integer info for the given marker.
   */
  const unsigned short* GetWallFunctionIntInfo(const string& marker) const;

  /*!
   * \brief Get the additional double info for the wall function treatment
            for the given boundary marker.
   * \param[in] marker - String of the viscous wall marker.
   * \return Pointer to the double info for the given marker.
   */
  const su2double* GetWallFunctionDoubleInfo(const string& marker) const;

  /*!
   * \brief Get the type of wall and roughness height on a wall boundary (Heatflux or Isothermal).
   * \param[in] val_index - Index corresponding to the boundary.
   * \return The wall type and roughness height.
   */
  pair<WallType, su2double> GetWallRoughnessProperties(const string& marker) const;

  /*!
   * \brief Get the target (pressure, massflow, etc) at an engine inflow boundary.
   * \param[in] val_index - Index corresponding to the engine inflow boundary.
   * \return Target (pressure, massflow, etc) .
   */
  su2double GetEngineInflowTarget(const string& marker) const;

  /*!
   * \brief Get the fan face Mach number at an engine inflow boundary.
   * \param[in] marker - Name of the boundary.
   * \return The fan face Mach number.
   */
  su2double GetInflowMach(const string& marker) const;

  /*!
   * \brief Get the back pressure (static) at an engine inflow boundary.
   * \param[in] marker - Name of the boundary.
   * \return The engine inflow pressure.
   */
  su2double GetInflowPressure(const string& marker) const;

  /*!
   * \brief Get the mass flow rate at an engine inflow boundary.
   * \param[in] marker - Name of the boundary.
   * \return The engine mass flow rate.
   */
  su2double GetInflowMassFlow(const string& marker) const;

  /*!
   * \brief Get the percentage of reverse flow at an engine inflow boundary.
   * \param[in] marker - Name of the boundary.
   * \return The percentage of reverse flow.
   */
  su2double GetInflowReverseMassFlow(const string& marker) const;

  /*!
   * \brief Get the percentage of reverse flow at an engine inflow boundary.
   * \param[in] val_index - Index corresponding to the engine inflow boundary.
   * \return The percentage of reverse flow.
   */
  su2double GetInflowReverseMassFlow(unsigned short marker) const { return inflowReverseMassFlow[marker]; }

  /*!
   * \brief Get the total pressure at an engine inflow boundary.
   * \param[in] marker - Name of the boundary.
   * \return The total pressure.
   */
  su2double GetInflowTotalPressure(const string& marker) const;

  /*!
   * \brief Get the temperature (static) at an engine inflow boundary.
   * \param[in] marker - Name of the boundary.
   * \return The engine inflow temperature.
   */
  su2double GetInflowTemperature(const string& marker) const;

  /*!
   * \brief Get the total temperature at an engine inflow boundary.
   * \param[in] marker - Name of the boundary.
   * \return The engine inflow total temperature.
   */
  su2double GetInflowTotalTemperature(const string& marker) const;

  /*!
   * \brief Get the ram drag at an engine inflow boundary.
   * \param[in] marker - Name of the boundary.
   * \return The engine inflow ram drag.
   */
  su2double GetInflowRamDrag(const string& marker) const;

  /*!
   * \brief Get the force balance at an engine inflow boundary.
   * \param[in] marker - Name of the boundary.
   * \return The engine inflow force balance.
   */
  su2double GetInflowForce(const string& marker) const;

  /*!
   * \brief Get the power at an engine inflow boundary.
   * \param[in] marker - Name of the boundary.
   * \return The engine inflow power.
   */
  su2double GetInflowPower(const string& marker) const;

  /*!
   * \brief Get the back pressure (static) at an engine exhaust boundary.
   * \param[in] marker - Name of the boundary.
   * \return The engine exhaust pressure.
   */
  su2double GetExhaustPressure(const string& marker) const;

  /*!
   * \brief Get the temperature (static) at an engine exhaust boundary.
   * \param[in] marker - Name of the boundary.
   * \return The engine exhaust temperature.
   */
  su2double GetExhaustTemperature(const string& marker) const;

  /*!
   * \brief Get the massflow at an engine exhaust boundary.
   * \param[in] marker - Name of the boundary.
   * \return The engine exhaust massflow.
   */
  su2double GetExhaustMassFlow(const string& marker) const;

  /*!
   * \brief Get the total pressure at an engine exhaust boundary.
   * \param[in] marker - Name of the boundary.
   * \return The engine exhaust total pressure.
   */
  su2double GetExhaustTotalPressure(const string& marker) const;

  /*!
   * \brief Get the total temperature at an engine exhaust boundary.
   * \param[in] marker - Name of the boundary.
   * \return The total temperature.
   */
  su2double GetExhaustTotalTemperature(const string& marker) const;

  /*!
   * \brief Get the gross thrust at an engine exhaust boundary.
   * \param[in] marker - Name of the boundary.
   * \return Gross thrust.
   */
  su2double GetExhaustGrossThrust(const string& marker) const;

  /*!
   * \brief Get the force balance at an engine exhaust boundary.
   * \param[in] marker - Name of the boundary.
   * \return Force balance.
   */
  su2double GetExhaustForce(const string& marker) const;

  /*!
   * \brief Get the power at an engine exhaust boundary.
   * \param[in] marker - Name of the boundary.
   * \return Power.
   */
  su2double GetExhaustPower(const string& marker) const;

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetInflowMach(unsigned short marker, su2double fanfaceMach) { inflowMach[marker] = fanfaceMach; }

  /*!
   * \brief Set the fan face static pressure at an engine inflow boundary.
   * \param[in] val_index - Index corresponding to the engine inflow boundary.
   * \param[in] fanfacePressure - Fan face static pressure.
   */
  void SetInflowPressure(unsigned short marker, su2double fanfacePressure) { inflowPressure[marker] = fanfacePressure; }

  /*!
   * \brief Set the massflow at an engine inflow boundary.
   * \param[in] val_index - Index corresponding to the engine inflow boundary.
   * \param[in] fanfaceMassflow - Massflow.
   */
  void SetInflowMassFlow(unsigned short marker, su2double fanfaceMassflow) { inflowMassFlow[marker] = fanfaceMassflow; }

  /*!
   * \brief Set the reverse flow at an engine inflow boundary.
   * \param[in] val_index - Index corresponding to the engine inflow boundary.
   * \param[in] fanfaceReversemassflow - reverse flow.
   */
  void SetInflowReverseMassFlow(unsigned short marker, su2double fanfaceReversemassflow) {
    inflowReverseMassFlow[marker] = fanfaceReversemassflow;
  }

  /*!
   * \brief Set the fan face total pressure at an engine inflow boundary.
   * \param[in] val_index - Index corresponding to the engine inflow boundary.
   * \param[in] fanfaceTotalpressure - Fan face total pressure.
   */
  void SetInflowTotalPressure(unsigned short marker, su2double fanfaceTotalpressure) {
    inflowTotalPressure[marker] = fanfaceTotalpressure;
  }

  /*!
   * \brief Set the fan face static temperature at an engine inflow boundary.
   * \param[in] val_index - Index corresponding to the engine inflow boundary.
   * \param[in] val_fanface_pressure - Fan face static temperature.
   */
  void SetInflowTemperature(unsigned short marker, su2double fanfaceTemperature) {
    inflowTemperature[marker] = fanfaceTemperature;
  }

  /*!
   * \brief Set the fan face total temperature at an engine inflow boundary.
   * \param[in] val_index - Index corresponding to the engine inflow boundary.
   * \param[in] fanfaceTotaltemperature - Fan face total temperature.
   */
  void SetInflowTotalTemperature(unsigned short marker, su2double fanfaceTotaltemperature) {
    inflowTotalTemperature[marker] = fanfaceTotaltemperature;
  }

  /*!
   * \brief Set the ram drag temperature at an engine inflow boundary.
   * \param[in] val_index - Index corresponding to the engine inflow boundary.
   * \param[in] fanfaceRamdrag - Ram drag value.
   */
  void SetInflowRamDrag(unsigned short marker, su2double fanfaceRamdrag) { inflowRamDrag[marker] = fanfaceRamdrag; }

  /*!
   * \brief Set the force balance at an engine inflow boundary.
   * \param[in] val_index - Index corresponding to the engine inflow boundary.
   * \param[in] fanfaceForce - Fan face force.
   */
  void SetInflowForce(unsigned short marker, su2double fanfaceForce) { inflowForce[marker] = fanfaceForce; }

  /*!
   * \brief Set the power at an engine inflow boundary.
   * \param[in] val_index - Index corresponding to the engine inflow boundary.
   * \param[in] val_fanface_force - Power.
   */
  void SetInflowPower(unsigned short marker, su2double fanfacePower) { inflowPower[marker] = fanfacePower; }

  /*!
   * \brief Set the back pressure (static) at an engine exhaust boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \param[in] valExhaustPressure - Exhaust static pressure.
   */
  void SetExhaustPressure(unsigned short marker, su2double valExhaustPressure) {
    exhaustPressure[marker] = valExhaustPressure;
  }

  /*!
   * \brief Set the temperature (static) at an engine exhaust boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \param[in] exhaustTemp - Exhaust static temperature.
   */
  void SetExhaustTemperature(unsigned short marker, su2double exhaustTemp) { exhaustTemperature[marker] = exhaustTemp; }

  /*!
   * \brief Set the back pressure (static) at an engine exhaust boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \param[in] val_exhaust_temp - Exhaust static temperature.
   */
  void SetExhaustMassFlow(unsigned short marker, su2double exhaustMassflow) {
    exhaustMassFlow[marker] = exhaustMassflow;
  }

  /*!
   * \brief Set the back pressure (total) at an engine exhaust boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \param[in] exhaustTotalpressure - Exhaust total pressure.
   */
  void SetExhaustTotalPressure(unsigned short marker, su2double exhaustTotalpressure) {
    exhaustTotalPressure[marker] = exhaustTotalpressure;
  }

  /*!
   * \brief Set the total temperature at an engine exhaust boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \param[in] exhaustTotaltemp - Exhaust total temperature.
   */
  void SetExhaustTotalTemperature(unsigned short marker, su2double exhaustTotaltemp) {
    exhaustTotalTemperature[marker] = exhaustTotaltemp;
  }

  /*!
   * \brief Set the gross thrust at an engine exhaust boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \param[in] exhaustGrossthrust - Exhaust gross thrust temperature.
   */
  void SetExhaustGrossThrust(unsigned short marker, su2double exhaustGrossthrust) {
    exhaustGrossThrust[marker] = exhaustGrossthrust;
  }

  /*!
   * \brief Set the force balance at an engine exhaust boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \param[in] valExhaustForce - Exhaust force balance.
   */
  void SetExhaustForce(unsigned short marker, su2double valExhaustForce) { exhaustForce[marker] = valExhaustForce; }

  /*!
   * \brief Set the power at an engine exhaust boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \param[in] valExhaustPower - Exhaust power.
   */
  void SetExhaustPower(unsigned short marker, su2double valExhaustPower) { exhaustPower[marker] = valExhaustPower; }

  /*!
   * \brief Set the back pressure (static) at an outlet boundary.
   * \param[in] marker - Index corresponding to a particular engine boundary.
   * \param[in] valEngineMach - Exhaust power.
   */
  void SetEngineMach(unsigned short marker, su2double valEngineMach) { engineMach[marker] = valEngineMach; }

  /*!
   * \brief Set the back pressure (static) at an outlet boundary.
   * \param[in] marker - Index corresponding to a particular engine boundary.
   * \param[in] valEngineForce - Exhaust power.
   */
  void SetEngineForce(unsigned short marker, su2double valEngineForce) { engineForce[marker] = valEngineForce; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] marker - Index corresponding to a particular engine boundary.
   * \param[in] valEnginePower - Exhaust power.
   */
  void SetEnginePower(unsigned short marker, su2double valEnginePower) { enginePower[marker] = valEnginePower; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] marker - Index corresponding to a particular engine boundary.
   * \param[in] engineNetthrust - Exhaust power.
   */
  void SetEngineNetThrust(unsigned short marker, su2double engineNetthrust) {
    engineNetThrust[marker] = engineNetthrust;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] marker - Index corresponding to a particular engine boundary.
   * \param[in] engineGrossthrust - Exhaust power.
   */
  void SetEngineGrossThrust(unsigned short marker, su2double engineGrossthrust) {
    engineGrossThrust[marker] = engineGrossthrust;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] marker - Index corresponding to a particular engine boundary.
   * \param[in] valEngineArea - Exhaust power.
   */
  void SetEngineArea(unsigned short marker, su2double valEngineArea) { engineArea[marker] = valEngineArea; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] marker - Index corresponding to a particular engine boundary.
   * \return The outlet pressure.
   */
  su2double GetEngineMach(unsigned short marker) const { return engineMach[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] marker - Index corresponding to a particular engine boundary.
   * \return The outlet pressure.
   */
  su2double GetEngineForce(unsigned short marker) const { return engineForce[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] marker - Index corresponding to a particular engine boundary.
   * \return The outlet pressure.
   */
  su2double GetEnginePower(unsigned short marker) const { return enginePower[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] marker - Index corresponding to a particular engine boundary.
   * \return The outlet pressure.
   */

  su2double GetEngineNetThrust(unsigned short marker) const { return engineNetThrust[marker]; }
  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] marker - Index corresponding to a particular engine boundary.
   * \return The outlet pressure.
   */

  su2double GetEngineGrossThrust(unsigned short marker) const { return engineGrossThrust[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] marker - Index corresponding to a particular engine boundary.
   * \return The outlet pressure.
   */
  su2double GetEngineArea(unsigned short marker) const { return engineArea[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskInletTemperature(unsigned short marker, su2double actdiskTemp) {
    actDiskInletTemperature[marker] = actdiskTemp;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskInletTotalTemperature(unsigned short marker, su2double actdiskTotaltemp) {
    actDiskInletTotalTemperature[marker] = actdiskTotaltemp;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskInletTemperature(const string& marker) const;

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskInletTotalTemperature(const string& marker) const;

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskOutletTemperature(unsigned short marker, su2double actdiskTemp) {
    actDiskOutletTemperature[marker] = actdiskTemp;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskOutletTotalTemperature(unsigned short marker, su2double actdiskTotaltemp) {
    actDiskOutletTotalTemperature[marker] = actdiskTotaltemp;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskOutletTemperature(const string& marker) const;

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskOutletTotalTemperature(const string& marker) const;

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskInletMassFlow(const string& marker) const;

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskInletMassFlow(unsigned short marker, su2double actdiskMassflow) {
    actDiskInletMassFlow[marker] = actdiskMassflow;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskOutletMassFlow(const string& marker) const;

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskOutletMassFlow(unsigned short marker, su2double actdiskMassflow) {
    actDiskOutletMassFlow[marker] = actdiskMassflow;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskInletPressure(const string& marker) const;

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskInletTotalPressure(const string& marker) const;

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskDeltaPress(unsigned short marker) const { return actDiskDeltaPress[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskDeltaTemp(unsigned short marker) const { return actDiskDeltaTemp[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskTotalPressRatio(unsigned short marker) const { return actDiskTotalPressRatio[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskTotalTempRatio(unsigned short marker) const { return actDiskTotalTempRatio[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskStaticPressRatio(unsigned short marker) const { return actDiskStaticPressRatio[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskStaticTempRatio(unsigned short marker) const { return actDiskStaticTempRatio[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskNetThrust(unsigned short marker) const { return actDiskNetThrust[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskBCThrust(unsigned short marker) const { return actDiskBCThrust[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskBCThrustOld(unsigned short marker) const { return actDiskBCThrustOld[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskGrossThrust(unsigned short marker) const { return actDiskGrossThrust[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskArea(unsigned short marker) const { return actDiskArea[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskReverseMassFlow(unsigned short marker) const { return actDiskReverseMassFlow[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskInletRamDrag(const string& marker) const;

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskInletForce(const string& marker) const;

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskInletPower(const string& marker) const;

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskInletPressure(unsigned short marker, su2double actdiskPress) {
    actDiskInletPressure[marker] = actdiskPress;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskInletTotalPressure(unsigned short marker, su2double actdiskTotalpress) {
    actDiskInletTotalPressure[marker] = actdiskTotalpress;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskDeltaPress(unsigned short marker, su2double actdiskDeltapress) {
    actDiskDeltaPress[marker] = actdiskDeltapress;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskPower(unsigned short marker, su2double actdiskPower) { actDiskPower[marker] = actdiskPower; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskMassFlow(unsigned short marker, su2double actdiskMassflow) {
    actDiskMassFlow[marker] = actdiskMassflow;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskMach(unsigned short marker, su2double actdiskMach) { actDiskMach[marker] = actdiskMach; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskForce(unsigned short marker, su2double actdiskForce) { actDiskForce[marker] = actdiskForce; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetOutletMassFlow(const string& marker) const;

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetOutletMassFlow(unsigned short marker, su2double massflow) { outletMassFlow[marker] = massflow; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetOutletDensity(const string& marker) const;

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetOutletDensity(unsigned short marker, su2double density) { outletDensity[marker] = density; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetOutletArea(const string& marker) const;

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetOutletArea(unsigned short marker, su2double area) { outletArea[marker] = area; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetSurfaceDC60(unsigned short marker, su2double surfaceDistortion) { surfaceDC60[marker] = surfaceDistortion; }

  /*!
   * \brief Set the massflow at the surface.
   * \param[in] marker - Index corresponding to the outlet boundary.
   * \param[in] surfaceMassflow - Value of the mass flow.
   */
  void SetSurfaceMassFlow(unsigned short marker, su2double surfaceMassflow) {
    surfaceMassFlow[marker] = surfaceMassflow;
  }

  /*!
   * \brief Set the mach number at the surface.
   * \param[in] marker - Index corresponding to the outlet boundary.
   * \param[in] val_surface_massflow - Value of the mach number.
   */
  void SetSurfaceMach(unsigned short marker, su2double valSurfaceMach) { surfaceMach[marker] = valSurfaceMach; }

  /*!
   * \brief Set the temperature at the surface.
   * \param[in] marker - Index corresponding to the outlet boundary.
   * \param[in] val_surface_massflow - Value of the temperature.
   */
  void SetSurfaceTemperature(unsigned short marker, su2double valSurfaceTemperature) {
    surfaceTemperature[marker] = valSurfaceTemperature;
  }

  /*!
   * \brief Set the pressure at the surface.
   * \param[in] marker - Index corresponding to the outlet boundary.
   * \param[in] val_surface_massflow - Value of the pressure.
   */
  void SetSurfacePressure(unsigned short marker, su2double valSurfacePressure) {
    surfacePressure[marker] = valSurfacePressure;
  }

  /*!
   * \brief Set the density at the surface.
   * \param[in] marker - Index corresponding to the outlet boundary.
   * \param[in] valSurfaceDensity - Value of the density.
   */
  void SetSurfaceDensity(unsigned short marker, su2double valSurfaceDensity) {
    surfaceDensity[marker] = valSurfaceDensity;
  }

  /*!
   * \brief Set the enthalpy at the surface.
   * \param[in] marker - Index corresponding to the outlet boundary.
   * \param[in] val_surface_density - Value of the density.
   */
  void SetSurfaceEnthalpy(unsigned short marker, su2double valSurfaceEnthalpy) {
    surfaceEnthalpy[marker] = valSurfaceEnthalpy;
  }

  /*!
   * \brief Set the normal velocity at the surface.
   * \param[in] marker - Index corresponding to the outlet boundary.
   * \param[in] surfaceNormalvelocity - Value of the normal velocity.
   */
  void SetSurfaceNormalVelocity(unsigned short marker, su2double surfaceNormalvelocity) {
    surfaceNormalVelocity[marker] = surfaceNormalvelocity;
  }

  /*!
   * \brief Set the streamwise flow uniformity at the surface.
   * \param[in] marker - Index corresponding to the outlet boundary.
   * \param[in] surfaceStreamwiseuniformity - Value of the streamwise flow uniformity.
   */
  void SetSurfaceUniformity(unsigned short marker, su2double surfaceStreamwiseuniformity) {
    surfaceUniformity[marker] = surfaceStreamwiseuniformity;
  }

  /*!
   * \brief Set the secondary flow strength at the surface.
   * \param[in] marker - Index corresponding to the outlet boundary.
   * \param[in] surfaceSecondarystrength - Value of the secondary flow strength.
   */
  void SetSurfaceSecondaryStrength(unsigned short marker, su2double surfaceSecondarystrength) {
    surfaceSecondaryStrength[marker] = surfaceSecondarystrength;
  }

  /*!
   * \brief Set the relative secondary flow strength at the surface.
   * \param[in] marker - Index corresponding to the outlet boundary.
   * \param[in] surfaceSecondaryoverstream - Value of the relative seondary flow strength.
   */
  void SetSurfaceSecondOverUniform(unsigned short marker, su2double surfaceSecondaryoverstream) {
    surfaceSecondOverUniform[marker] = surfaceSecondaryoverstream;
  }

  /*!
   * \brief Set the momentum distortion at the surface.
   * \param[in] marker - Index corresponding to the outlet boundary.
   * \param[in] surfaceMomentumdistortion - Value of the momentum distortion.
   */
  void SetSurfaceMomentumDistortion(unsigned short marker, su2double surfaceMomentumdistortion) {
    surfaceMomentumDistortion[marker] = surfaceMomentumdistortion;
  }

  /*!
   * \brief Set the total temperature at the surface.
   * \param[in] marker - Index corresponding to the outlet boundary.
   * \param[in] surfaceTotaltemperature - Value of the total temperature.
   */
  void SetSurfaceTotalTemperature(unsigned short marker, su2double surfaceTotaltemperature) {
    surfaceTotalTemperature[marker] = surfaceTotaltemperature;
  }

  /*!
   * \brief Set the total pressure at the surface.
   * \param[in] marker - Index corresponding to the outlet boundary.
   * \param[in] surfaceTotalpressure - Value of the total pressure.
   */
  void SetSurfaceTotalPressure(unsigned short marker, su2double surfaceTotalpressure) {
    surfaceTotalPressure[marker] = surfaceTotalpressure;
  }

  /*!
   * \brief Set the pressure drop between two surfaces.
   * \param[in] marker - Index corresponding to the outlet boundary.
   * \param[in] surfacePressuredrop - Value of the pressure drop.
   */
  void SetSurfacePressureDrop(unsigned short marker, su2double surfacePressuredrop) {
    surfacePressureDrop[marker] = surfacePressuredrop;
  }

  /*!
   * \brief Set the average of species_0 at the surface.
   * \param[in] marker - Index corresponding to boundary.
   * \param[in] valSurfaceSpecies0 - Value of avg species_0.
   */
  void SetSurfaceSpecies0(unsigned short marker, su2double valSurfaceSpecies0) {
    surfaceSpecies0[marker] = valSurfaceSpecies0;
  }

  /*!
   * \brief Set the species variance at the surface.
   * \param[in] marker - Index corresponding to boundary.
   * \param[in] valSurfaceSpeciesVariance - Value of the species variance.
   */
  void SetSurfaceSpeciesVariance(unsigned short marker, su2double valSurfaceSpeciesVariance) {
    surfaceSpeciesVariance[marker] = valSurfaceSpeciesVariance;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetSurfaceIDC(unsigned short marker, su2double surfaceDistortion) { surfaceIDC[marker] = surfaceDistortion; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetSurfaceIDCMach(unsigned short marker, su2double surfaceDistortion) {
    surfaceIDCMach[marker] = surfaceDistortion;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetSurfaceIDR(unsigned short marker, su2double surfaceDistortion) { surfaceIDR[marker] = surfaceDistortion; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskDeltaTemp(unsigned short marker, su2double actdiskDeltatemp) {
    actDiskDeltaTemp[marker] = actdiskDeltatemp;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskTotalPressRatio(unsigned short marker, su2double actdiskPressratio) {
    actDiskTotalPressRatio[marker] = actdiskPressratio;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskTotalTempRatio(unsigned short marker, su2double actdiskTempratio) {
    actDiskTotalTempRatio[marker] = actdiskTempratio;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskStaticPressRatio(unsigned short marker, su2double actdiskPressratio) {
    actDiskStaticPressRatio[marker] = actdiskPressratio;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskStaticTempRatio(unsigned short marker, su2double actdiskTempratio) {
    actDiskStaticTempRatio[marker] = actdiskTempratio;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskNetThrust(unsigned short marker, su2double actdiskNetthrust) {
    actDiskNetThrust[marker] = actdiskNetthrust;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskBCThrust(const string& marker, su2double actdiskBcthrust);

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskBCThrust(unsigned short marker, su2double actdiskBcthrust) {
    actDiskBCThrust[marker] = actdiskBcthrust;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskBCThrustOld(const string& marker, su2double actdiskBcthrustOld);

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskBCThrustOld(unsigned short marker, su2double actdiskBcthrustOld) {
    actDiskBCThrustOld[marker] = actdiskBcthrustOld;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskGrossThrust(unsigned short marker, su2double actdiskGrossthrust) {
    actDiskGrossThrust[marker] = actdiskGrossthrust;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskArea(unsigned short marker, su2double actdiskArea) { actDiskArea[marker] = actdiskArea; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskInletReverseMassFlow(unsigned short marker, su2double actdiskArea) {
    actDiskReverseMassFlow[marker] = actdiskArea;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskInletRamDrag(unsigned short marker, su2double actdiskRamdrag) {
    actDiskInletRamDrag[marker] = actdiskRamdrag;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskInletForce(unsigned short marker, su2double actdiskForce) { actDiskInletForce[marker] = actdiskForce; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskInletPower(unsigned short marker, su2double actdiskPower) { actDiskInletPower[marker] = actdiskPower; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskPower(unsigned short marker) const { return actDiskPower[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskMassFlow(unsigned short marker) const { return actDiskMassFlow[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskMach(unsigned short marker) const { return actDiskMach[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskForce(unsigned short marker) const { return actDiskForce[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetSurfaceDC60(unsigned short marker) const { return surfaceDC60[marker]; }

  /*!
   * \brief Get the massflow at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The massflow.
   */
  su2double GetSurfaceMassFlow(unsigned short marker) const { return surfaceMassFlow[marker]; }

  /*!
   * \brief Get the mach number at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The mach number.
   */
  su2double GetSurfaceMach(unsigned short marker) const { return surfaceMach[marker]; }

  /*!
   * \brief Get the temperature at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The temperature.
   */
  su2double GetSurfaceTemperature(unsigned short marker) const { return surfaceTemperature[marker]; }

  /*!
   * \brief Get the pressure at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The pressure.
   */
  su2double GetSurfacePressure(unsigned short marker) const { return surfacePressure[marker]; }

  /*!
   * \brief Get the density at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The density.
   */
  su2double GetSurfaceDensity(unsigned short marker) const { return surfaceDensity[marker]; }

  /*!
   * \brief Get the enthalpy at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The density.
   */
  su2double GetSurfaceEnthalpy(unsigned short marker) const { return surfaceEnthalpy[marker]; }

  /*!
   * \brief Get the normal velocity at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The normal velocity.
   */
  su2double GetSurfaceNormalVelocity(unsigned short marker) const { return surfaceNormalVelocity[marker]; }

  /*!
   * \brief Get the streamwise flow uniformity at the surface.
   * \param[in] marker - Index corresponding to the outlet boundary.
   * \return The streamwise flow uniformity.
   */
  su2double GetSurfaceUniformity(unsigned short marker) const { return surfaceUniformity[marker]; }

  /*!
   * \brief Get the secondary flow strength at the surface.
   * \param[in] marker - Index corresponding to the outlet boundary.
   * \return The secondary flow strength.
   */
  su2double GetSurfaceSecondaryStrength(unsigned short marker) const { return surfaceSecondaryStrength[marker]; }

  /*!
   * \brief Get the relative secondary flow strength at the surface.
   * \param[in] marker - Index corresponding to the outlet boundary.
   * \return The relative seondary flow strength.
   */
  su2double GetSurfaceSecondOverUniform(unsigned short marker) const { return surfaceSecondOverUniform[marker]; }

  /*!
   * \brief Get the momentum distortion at the surface.
   * \param[in] marker - Index corresponding to the outlet boundary.
   * \return The momentum distortion.
   */
  su2double GetSurfaceMomentumDistortion(unsigned short marker) const { return surfaceMomentumDistortion[marker]; }

  /*!
   * \brief Get the total temperature at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The total temperature.
   */
  su2double GetSurfaceTotalTemperature(unsigned short marker) const { return surfaceTotalTemperature[marker]; }

  /*!
   * \brief Get the total pressure at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The total pressure.
   */
  su2double GetSurfaceTotalPressure(unsigned short marker) const { return surfaceTotalPressure[marker]; }

  /*!
   * \brief Get the pressure drop between two surfaces.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The pressure drop.
   */
  su2double GetSurfacePressureDrop(unsigned short marker) const { return surfacePressureDrop[marker]; }

  /*!
   * \brief Get avg species_0 at a boundary.
   * \param[in] val_index - Index corresponding to the boundary.
   * \return The avg species_0.
   */
  su2double GetSurfaceSpecies0(unsigned short marker) const { return surfaceSpecies0[marker]; }

  /*!
   * \brief Get the species variance at a boundary.
   * \param[in] val_index - Index corresponding to the boundary.
   * \return The species variance.
   */
  su2double GetSurfaceSpeciesVariance(unsigned short marker) const { return surfaceSpeciesVariance[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetSurfaceIDC(unsigned short marker) const { return surfaceIDC[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetSurfaceIDCMach(unsigned short marker) const { return surfaceIDCMach[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetSurfaceIDR(unsigned short marker) const { return surfaceIDR[marker]; }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskOutletPressure(const string& marker) const;

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskOutletTotalPressure(const string& marker) const;

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskOutletGrossThrust(const string& marker) const;

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskOutletForce(const string& marker) const;

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  su2double GetActDiskOutletPower(const string& marker) const;

  /*!
   * \brief Get the thrust at the actuator disk outlet boundary.
   * \param[in] marker - Marker corresponding to the outlet (actuator disk) boundary.
   * \return The outlet (actuator disk) thrust.
   */
  su2double GetActDiskOutletThrustBEM(string marker) const;

  /*!
   * \brief Get the torque at the actuator disk outlet boundary.
   * \param[in] marker - Marker corresponding to the outlet boundary.
   * \return The outlet (actuator disk) torque.
   */
  su2double GetActDiskOutletTorqueBEM(string marker) const;

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskOutletPressure(unsigned short marker, su2double actdiskPress) {
    actDiskOutletPressure[marker] = actdiskPress;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskOutletTotalPressure(unsigned short marker, su2double actdiskTotalpress) {
    actDiskOutletTotalPressure[marker] = actdiskTotalpress;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskOutletGrossThrust(unsigned short marker, su2double actdiskGrossthrust) {
    actDiskOutletGrossThrust[marker] = actdiskGrossthrust;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskOutletForce(unsigned short marker, su2double actdiskForce) {
    actDiskOutletForce[marker] = actdiskForce;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] val_index - Index corresponding to the outlet boundary.
   * \return The outlet pressure.
   */
  void SetActDiskOutletPower(unsigned short marker, su2double actdiskPower) {
    actDiskOutletPower[marker] = actdiskPower;
  }

  /*!
   * \brief Set the thrust at the outlet (actuator disk) boundary.
   * \param[in] marker - Marker corresponding to the outlet (actuator disk) boundary.
   * \param[in] actdiskThrustBem - Value of the actuator disk thrust.
   */
  void SetActDiskOutletThrustBEM(unsigned short marker, su2double actdiskThrustBem) {
    actDiskOutletThrustBEM[marker] = actdiskThrustBem;
  }

  /*!
   * \brief Get the back pressure (static) at an outlet boundary.
   * \param[in] marker - Marker corresponding to the outlet boundary.
   * \param[in] actdiskTorqueBem - Value of the actuator disk torque.
   */
  void SetActDiskOutletTorqueBEM(unsigned short marker, su2double actdiskTorqueBem) {
    actDiskOutletTorqueBEM[marker] = actdiskTorqueBem;
  }

  /*!
   * \brief Get the displacement value at an displacement boundary.
   * \param[in] valMarker - Index corresponding to the displacement boundary.
   * \return The displacement value.
   */
  su2double GetDisplValue(const string& valMarker) const;

  /*!
   * \brief Get the force value at an load boundary.
   * \param[in] valMarker - Index corresponding to the load boundary.
   * \return The load value.
   */
  su2double GetLoadValue(const string& valMarker) const;

  /*!
   * \brief Get the constant value at a damper boundary.
   * \param[in] valMarker - Index corresponding to the load boundary.
   * \return The damper constant.
   */
  su2double GetDamperConstant(const string& valMarker) const;

  /*!
   * \brief Get the force value at a load boundary defined in cartesian coordinates.
   * \param[in] valMarker - Index corresponding to the load boundary.
   * \return The load value.
   */
  su2double GetLoadDirValue(const string& valMarker) const;

  /*!
   * \brief Get the force multiplier at a load boundary in cartesian coordinates.
   * \param[in] valMarker - Index corresponding to the load boundary.
   * \return The load multiplier.
   */
  su2double GetLoadDirMultiplier(const string& valMarker) const;

  /*!
   * \brief Get the force value at a load boundary defined in cartesian coordinates.
   * \param[in] valMarker - Index corresponding to the load boundary.
   * \return The load value.
   */
  su2double GetDispDirValue(const string& valMarker) const;

  /*!
   * \brief Get the force multiplier at a load boundary in cartesian coordinates.
   * \param[in] valMarker - Index corresponding to the load boundary.
   * \return The load multiplier.
   */
  su2double GetDispDirMultiplier(const string& valMarker) const;

  /*!
   * \brief Get the force direction at a loaded boundary in cartesian coordinates.
   * \param[in] valMarker - Index corresponding to the load boundary.
   * \return The load direction.
   */
  const su2double* GetLoadDir(const string& valMarker) const;

  /*!
   * \brief Get the force direction at a loaded boundary in cartesian coordinates.
   * \param[in] valMarker - Index corresponding to the load boundary.
   * \return The load direction.
   */
  const su2double* GetDispDir(const string& valMarker) const;

  /*!
   * \brief Get name of the arbitrary mesh motion input file.
   * \return File name of the arbitrary mesh motion input file.
   */
  string GetDVFilename(void) const { return dvFilename; }

  /*!
   * \brief Get name of the unordered ASCII volume sensitivity file.
   * \return File name of the unordered ASCII volume sensitivity file.
   */
  string GetDVUnorderedSensFilename(void) const { return dvUnorderedSensFilename; }

  /*!
   * \brief Get name of the unordered ASCII surface sensitivity file.
   * \return File name of the unordered ASCII surface sensitivity file.
   */
  string GetDVSensFilename(void) const { return dvSensFilename; }

  /*!
   * \brief Set the config options.
   */
  void SetConfigOptions();

  /*!
   * \brief Set the config file parsing.
   */
  void SetConfigParsing(char caseFilename[MAX_STRING_SIZE]);

  /*!
   * \brief Set the config file parsing.
   */
  void SetConfigParsing(istream& configBuffer);

  /*!
   * \brief Set the config file parsing.
   */
  bool SetRunTimeParsing(char caseFilename[MAX_STRING_SIZE]);

  /*!
   * \brief Config file postprocessing.
   */
  void SetPostprocessing(Su2Component software, unsigned short izone, unsigned short nDim);

  /*!
   * \brief Config file markers processing.
   */
  void SetMarkers(Su2Component software);

  /*!
   * \brief Config file output.
   */
  void SetOutput(Su2Component software, unsigned short izone);

  /*!
   * \brief Value of Aeroelastic solution coordinate at time n+1.
   */
  vector<vector<su2double> > GetAeroelasticNp1(unsigned short iMarker) const { return aeroelasticNp1[iMarker]; }

  /*!
   * \brief Value of Aeroelastic solution coordinate at time n.
   */
  vector<vector<su2double> > GetAeroelasticN(unsigned short iMarker) const { return aeroelasticN[iMarker]; }

  /*!
   * \brief Value of Aeroelastic solution coordinate at time n-1.
   */
  vector<vector<su2double> > GetAeroelasticN1(unsigned short iMarker) const { return aeroelasticN1[iMarker]; }

  /*!
   * \brief Value of Aeroelastic solution coordinate at time n+1.
   */
  void SetAeroelasticNp1(unsigned short iMarker, vector<vector<su2double> > solution) {
    aeroelasticNp1[iMarker] = solution;
  }

  /*!
   * \brief Value of Aeroelastic solution coordinate at time n from time n+1.
   */
  void SetAeroelasticN(void) { aeroelasticN = aeroelasticNp1; }

  /*!
   * \brief Value of Aeroelastic solution coordinate at time n-1 from time n.
   */
  void SetAeroelasticN1(void) { aeroelasticN1 = aeroelasticN; }

  /*!
   * \brief Aeroelastic Flutter Speed Index.
   */
  su2double GetAeroelasticFlutterSpeedIndex(void) const { return flutterSpeedIndex; }

  /*!
   * \brief Uncoupled Aeroelastic Frequency Plunge.
   */
  su2double GetAeroelasticFrequencyPlunge(void) const { return plungeNaturalFrequency; }

  /*!
   * \brief Uncoupled Aeroelastic Frequency Pitch.
   */
  su2double GetAeroelasticFrequencyPitch(void) const { return pitchNaturalFrequency; }

  /*!
   * \brief Aeroelastic Airfoil Mass Ratio.
   */
  su2double GetAeroelasticAirfoilMassRatio(void) const { return airfoilMassRatio; }

  /*!
   * \brief Aeroelastic center of gravity location.
   */
  su2double GetAeroelasticCGLocation(void) const { return cgLocation; }

  /*!
   * \brief Aeroelastic radius of gyration squared.
   */
  su2double GetAeroelasticRadiusGyrationSquared(void) const { return radiusGyrationSquared; }

  /*!
   * \brief Aeroelastic solve every x inner iteration.
   */
  unsigned short GetAeroelasticIter(void) const { return aeroelasticIter; }

  /*!
   * \brief Value of plunging coordinate.
   * \param[in] marker - the marker we are monitoring.
   * \return Value of plunging coordinate.
   */
  su2double GetAeroelasticPlunge(unsigned short marker) const { return aeroelasticPlunge[marker]; }

  /*!
   * \brief Value of pitching coordinate.
   * \param[in] marker - the marker we are monitoring.
   * \return Value of pitching coordinate.
   */
  su2double GetAeroelasticPitch(unsigned short marker) const { return aeroelasticPitch[marker]; }

  /*!
   * \brief Value of plunging coordinate.
   * \param[in] marker - the marker we are monitoring.
   * \param[in] val - value of plunging coordinate.
   */
  void SetAeroelasticPlunge(unsigned short marker, su2double val) { aeroelasticPlunge[marker] = val; }

  /*!
   * \brief Value of pitching coordinate.
   * \param[in] marker - the marker we are monitoring.
   * \param[in] val - value of pitching coordinate.
   */
  void SetAeroelasticPitch(unsigned short marker, su2double val) { aeroelasticPitch[marker] = val; }

  /*!
   * \brief Get information about the aeroelastic simulation.
   * \return <code>TRUE</code> if it is an aeroelastic case; otherwise <code>FALSE</code>.
   */
  bool GetAeroelasticSimulation(void) const { return aeroelasticSimulation; }

  /*!
   * \brief Get information about the wind gust.
   * \return <code>TRUE</code> if there is a wind gust; otherwise <code>FALSE</code>.
   */
  bool GetWindGust(void) const { return windGust; }

  /*!
   * \brief Get the type of gust to simulate.
   * \return type of gust to use for the simulation.
   */
  unsigned short GetGustType(void) const { return gustType; }

  /*!
   * \brief Get the gust direction.
   * \return the gust direction.
   */
  unsigned short GetGustDir(void) const { return gustDir; }

  /*!
   * \brief Value of the gust wavelength.
   */
  su2double GetGustWaveLength(void) const { return gustWaveLength; }

  /*!
   * \brief Value of the number of gust periods.
   */
  su2double GetGustPeriods(void) const { return gustPeriods; }

  /*!
   * \brief Value of the gust amplitude.
   */
  su2double GetGustAmpl(void) const { return gustAmpl; }

  /*!
   * \brief Value of the time at which to begin the gust.
   */
  su2double GetGustBeginTime(void) const { return gustBeginTime; }

  /*!
   * \brief Value of the location ath which the gust begins.
   */
  su2double GetGustBeginLoc(void) const { return gustBeginLoc; }

  /*!
   * \brief Get whether fixed values for turbulence quantities are applied.
   * \return <code>TRUE</code> if fixed values are applied; otherwise <code>FALSE</code>.
   */
  bool GetTurbFixedValues(void) const { return turbFixedValues; }

  /*!
   * \brief Get shift of the upstream half-plane where fixed values for turbulence quantities are applied.
   * \details This half-plane is given by the condition that the dot product between the
   * coordinate vector and the normalized far-field velocity vector is less than what this
   * function returns.
   */
  su2double GetTurbFixedValuesMaxScalarProd(void) const { return turbFixedValuesMaxScalarProd; }

  /*!
   * \brief Get the number of iterations to evaluate the parametric coordinates.
   * \return Number of iterations to evaluate the parametric coordinates.
   */
  unsigned short GetnFFDIter(void) const { return nFFDIter; }

  /*!
   * \brief Get the tolerance of the point inversion algorithm.
   * \return Tolerance of the point inversion algorithm.
   */
  su2double GetFFDTol(void) const { return ffdTol; }

  /*!
   * \brief Get information about whether to do a check on self-intersections within
      the FFD box based on value on the Jacobian determinant.
   * \param[out] FFD_IntPrev: <code>TRUE</code> if FFD intersection prevention is active; otherwise <code>FALSE</code>.
   * \param[out] FFD_IntPrev_MaxIter: Maximum number of iterations in the intersection prevention procedure.
   * \param[out] FFD_IntPrev_MaxDepth: Maximum recursion depth in the intersection prevention procedure.
   */
  tuple<bool, unsigned short, unsigned short> GetFFDIntPrev(void) const {
    return make_tuple(ffdIntPrev, ffdIntPrevMaxIter, ffdIntPrevMaxDepth);
  }

  /*!
   * \brief Get information about whether to do a check on convexity of the mesh elements.
   * \param[out] ConvexityCheck: <code>TRUE</code> if convexity check is active; otherwise <code>FALSE</code>.
   * \param[out] ConvexityCheck_MaxIter: Maximum number of iterations in the convexity check.
   * \param[out] ConvexityCheck_MaxDepth: Maximum recursion depth in the convexity check.
   */
  tuple<bool, unsigned short, unsigned short> GetConvexityCheck(void) const {
    return make_tuple(convexityCheck, convexityCheckMaxIter, convexityCheckMaxDepth);
  }

  /*!
   * \brief Get the scale factor for the line search.
   * \return Scale factor for the line search.
   */
  su2double GetOptRelaxFactor(void) const { return optRelaxFactor; }

  /*!
   * \brief Get the bound for the line search.
   * \return Bound for the line search.
   */
  su2double GetOptLineSearchBound(void) const { return optLineSearchBound; }

  /*!
   * \brief Set the scale factor for the line search.
   * \param[in] scale - scale of the deformation.
   */
  void SetOptRelaxFactor(su2double scale) { optRelaxFactor = scale; }

  /*!
   * \brief Get the node number of the CV to visualize.
   * \return Node number of the CV to visualize.
   */
  long GetVisualizeCV(void) const { return visualizeCV; }

  /*!
   * \brief Get information about whether to use fixed CL mode.
   * \return <code>TRUE</code> if fixed CL mode is active; otherwise <code>FALSE</code>.
   */
  bool GetFixedCLMode(void) const { return fixedCLMode; }

  /*!
   * \brief Get information about whether to use fixed CL mode.
   * \return <code>TRUE</code> if fixed CL mode is active; otherwise <code>FALSE</code>.
   */
  bool GetEvalDOFDCX(void) const { return evalDOFDCX; }

  /*!
   * \brief Get information about whether to use fixed CL mode.
   * \return <code>TRUE</code> if fixed CL mode is active; otherwise <code>FALSE</code>.
   */
  bool GetDiscardInFiles(void) const { return discardInFiles; }

  /*!
   * \brief Get the value specified for the target CL.
   * \return Value of the target CL.
   */
  su2double GetTargetCL(void) const { return targetCL; }

  /*!
   * \brief Get the value for the lift curve slope for fixed CL mode.
   * \return Lift curve slope for fixed CL mode.
   */
  su2double GetdCLDAlpha(void) const { return dCLDAlpha; }

  /*!
   * \brief Number of iterations to evaluate dCL_dAlpha.
   * \return Number of iterations.
   */
  unsigned long GetIterDCLDAlpha(void) const { return iterDCLDAlpha; }

  /*!
   * \brief Get the value of iterations to re-evaluate the angle of attack.
   * \return Number of iterations.
   */
  unsigned long GetIterFixedNetThrust(void) const { return iterFixedNetThrust; }

  /*!
   * \brief Get the value of NetThrust_dBCThrust.
   * \return Value NetThrust_dBCThrust.
   */
  su2double GetdNetThrustDBCThrust(void) const { return dNetThrustDBCThrust; }

  /*!
   * \brief Get the value of iterations to re-evaluate the angle of attack.
   * \return Number of iterations.
   */
  unsigned long GetUpdateBCThrust(void) const { return updateBCThrust; }

  /*!
   * \brief Set the value of the boolean for updating AoA in fixed lift mode.
   * \param[in] update - the bool for whether to update the AoA.
   */
  void SetUpdateBCThrustBool(bool update) { updateBCThrustBool = update; }

  /*!
   * \brief Set the value of the boolean for updating AoA in fixed lift mode.
   * \param[in] update - the bool for whether to update the AoA.
   */
  void SetUpdateAoA(bool update) { updateAoA = update; }

  /*!
   * \brief Get information about whether to update the AoA for fixed lift mode.
   * \return <code>TRUE</code> if we should update the AoA for fixed lift mode; otherwise <code>FALSE</code>.
   */
  bool GetUpdateBCThrustBool(void) const { return updateBCThrustBool; }

  /*!
   * \brief Get information about whether to update the AoA for fixed lift mode.
   * \return <code>TRUE</code> if we should update the AoA for fixed lift mode; otherwise <code>FALSE</code>.
   */
  bool GetUpdateAoA(void) const { return updateAoA; }

  /*!
   * \brief Get the maximum number of iterations between AoA updates for fixed C_L mode
   * \return Number of maximum iterations between AoA updates
   */
  unsigned long GetUpdateAoAIterLimit(void) const { return updateAoAIterLimit; }

  /*!
   * \brief Get whether at the end of finite differencing (Fixed CL mode)
   * \return boolean indicating end of finite differencing mode (Fixed CL mode)
   */
  bool GetFiniteDifferenceMode(void) const { return finiteDifferenceMode; }

  /*!
   * \brief Set whether at the end of finite differencing (Fixed CL mode)
   */
  void SetFiniteDifferenceMode(bool fdMode) { finiteDifferenceMode = fdMode; }

  /*!
   * \brief Set the current number of non-physical nodes in the solution.
   * \param[in] valNonphysPoints - current number of non-physical points.
   */
  void SetNonphysicalPoints(unsigned long valNonphysPoints) { nonphysPoints = valNonphysPoints; }

  /*!
   * \brief Get the current number of non-physical nodes in the solution.
   * \return Current number of non-physical points.
   */
  unsigned long GetNonphysicalPoints(void) const { return nonphysPoints; }

  /*!
   * \brief Set the current number of non-physical reconstructions for 2nd-order upwinding.
   * \param[in] valNonphysReconstr - current number of non-physical reconstructions for 2nd-order upwinding.
   */
  void SetNonphysicalReconstr(unsigned long valNonphysReconstr) { nonphysReconstr = valNonphysReconstr; }

  /*!
   * \brief Get the current number of non-physical reconstructions for 2nd-order upwinding.
   * \return Current number of non-physical reconstructions for 2nd-order upwinding.
   */
  unsigned long GetNonphysicalReconstr(void) const { return nonphysReconstr; }

  /*!
   * \brief Start the timer for profiling subroutines.
   * \param[in] valStartTime - the value of the start time.
   */
  void GEMMTick(double* valStartTime) const;

  /*!
   * \brief Stop the timer for the GEMM profiling and store results.
   * \param[in] valStartTime - The value of the start time.
   * \param[in] m, N, K        - Matrix size of the GEMM call.
   */
  void GEMMTock(double valStartTime, int m, int n, int k) const;

  /*!
   * \brief Write a CSV file containing the results of the profiling.
   */
  void GEMMProfilingCSV(void);

  /*!
   * \brief Set freestream turbonormal for initializing solution.
   */
  void SetFreeStreamTurboNormal(const su2double* turboNormal);

  /*!
   * \brief Set freestream turbonormal for initializing solution.
   */
  const su2double* GetFreeStreamTurboNormal(void) const { return freeStreamTurboNormal; }

  /*!
   * \brief Set multizone properties.
   */
  void SetMultizone(const CConfig* driverConfig, const CConfig* const* configContainer);

  /*!
   * \brief Get the verbosity level of the console output.
   * \return Verbosity level for the console output.
   */
  unsigned short GetConsoleOutputVerb(void) const { return consoleOutputVerb; }

  /*!
   * \brief Get the kind of marker analyze marker (area-averaged, mass flux averaged, etc).
   * \return Kind of average.
   */
  unsigned short GetKindAverage(void) const { return kindAverage; }

  /*!
   * \brief Get the direct differentation method.
   * \return direct differentiation method.
   */
  unsigned short GetDirectDiff() const { return directDiff; }

  /*!
   * \brief Get the indicator whether we are solving an discrete adjoint problem.
   * \return the discrete adjoint indicator.
   */
  bool GetDiscreteAdjoint(void) const { return discreteAdjoint; }

  /*!
   * \brief Get the indicator whether a debug run for the discrete adjoint solver will be started.
   * \return the discrete adjoint debug indicator.
   */
  bool GetDiscreteAdjointDebug(void) const { return discreteAdjointDebug; }

  /*!
   * \brief Get the number of subiterations while a ramp is applied.
   * \return Number of FSI subiters.
   */
  unsigned short GetnIterFSIRamp(void) const { return nIterFSIRamp; }

  /*!
   * \brief Get Aitken's relaxation parameter for static relaxation cases.
   * \return Aitken's relaxation parameters.
   */
  su2double GetAitkenStatRelax(void) const { return aitkenStatRelax; }

  /*!
   * \brief Get Aitken's maximum relaxation parameter for dynamic relaxation cases and first iteration.
   * \return Aitken's relaxation parameters.
   */
  su2double GetAitkenDynMaxInit(void) const { return aitkenDynMaxInit; }

  /*!
   * \brief Get Aitken's maximum relaxation parameter for dynamic relaxation cases and first iteration.
   * \return Aitken's relaxation parameters.
   */
  su2double GetAitkenDynMinInit(void) const { return aitkenDynMinInit; }

  /*!
   * \brief Decide whether to apply centrifugal forces to the model.
   */
  bool GetCentrifugalForce(void) const { return centrifugalForce; }

  /*!
   * \brief Identifies if the mesh is matching or not (temporary, while implementing interpolation procedures).
   * \return <code>TRUE</code> if the mesh is matching, <code>FALSE</code> otherwise.
   */
  bool GetPseudoStatic(void) const { return pseudoStatic; }

  /*!
   * \brief Identifies if we want to restart from a steady or an unsteady solution.
   * \return <code>TRUE</code> if we restart from steady state solution, <code>FALSE</code> otherwise.
   */
  bool GetSteadyRestart(void) const { return steadyRestart; }

  /*!
   * \brief Get the current instance.
   * \return Current instance identifier.
   */
  unsigned short GetiInst(void) const { return iInst; }

  /*!
   * \brief Set the current instance.
   * \param[in] iInst - current instance identifier.
   */
  void SetiInst(unsigned short valIInst) { iInst = valIInst; }

  /*!
   * \brief Get Newmark alpha parameter.
   * \return Value of the Newmark alpha parameter.
   */
  su2double GetNewmarkBeta(void) const { return newmarkBeta; }

  /*!
   * \brief Get Newmark delta parameter.
   * \return Value of the Newmark delta parameter.
   */
  su2double GetNewmarkGamma(void) const { return newmarkGamma; }

  /*!
   * \brief Get the number of integration coefficients provided by the user.
   * \return Number of integration coefficients.
   */
  unsigned short GetnIntCoeffs(void) const { return nIntCoeffs; }

  /*!
   * \brief Get the number of different materials for the elasticity solver.
   * \return Number of different materials.
   */
  unsigned short GetnElasticityMat(void) const { return nElasticityMod; }

  /*!
   * \brief Get the integration coefficients for the Generalized Alpha - Newmark integration integration scheme.
   * \param[in] coeff - Index of the coefficient.
   * \return Alpha coefficient for the Runge-Kutta integration scheme.
   */
  su2double GetIntCoeffs(unsigned short coeff) const { return intCoeffs[coeff]; }

  /*!
   * \brief Get the number of different values for the modulus of the electric field.
   * \return Number of different values for the modulus of the electric field.
   */
  unsigned short GetnElectricField(void) const { return nElectricField; }

  /*!
   * \brief Get the dimensionality of the electric field.
   * \return Number of integration coefficients.
   */
  unsigned short GetnDimElectricField(void) const { return nDimElectricField; }

  /*!
   * \brief Get the values for the electric field modulus.
   * \param[in] coeff - Index of the coefficient.
   * \return Alpha coefficient for the Runge-Kutta integration scheme.
   */
  su2double GetElectricFieldMod(unsigned short coeff) const { return electricFieldMod[coeff]; }

  /*!
   * \brief Set the values for the electric field modulus.
   * \param[in] coeff - Index of the electric field.
   * \param[in] elField - Value of the electric field.
   */
  void SetElectricFieldMod(unsigned short coeff, su2double elField) { electricFieldMod[coeff] = elField; }

  /*!
   * \brief Get the direction of the electric field in reference configuration.
   * \param[in] val_coeff - Index of the coefficient.
   * \return Alpha coefficient for the Runge-Kutta integration scheme.
   */
  const su2double* GetElectricFieldDir(void) const { return electricFieldDir; }

  /*!
   * \brief Check if the user wants to apply the load as a ramp.
   * \return    <code>TRUE</code> means that the load is to be applied as a ramp.
   */
  bool GetRampLoad(void) const { return rampLoad; }

  /*!
   * \brief Get the maximum time of the ramp.
   * \return    Value of the max time while the load is linearly increased
   */
  su2double GetRampTime(void) const { return rampTime; }

  /*!
   * \brief Check if the user wants to apply the load as a ramp.
   * \return  <code>TRUE</code> means that the load is to be applied as a ramp.
   */
  bool GetRampAndReleaseLoad(void) const { return rampAndRelease; }

  /*!
   * \brief Check if the user wants to apply the load as a ramp.
   * \return  <code>TRUE</code> means that the load is to be applied as a ramp.
   */
  bool GetSineLoad(void) const { return sineLoad; }

  /*!
   * \brief Get the sine load properties.
   * \param[in] val_index - Index corresponding to the load boundary.
   * \return The pointer to the sine load values.
   */
  const su2double* GetLoadSine(void) const { return sineloadCoeff; }

  /*!
   * \brief Get the kind of load transfer method we want to use for dynamic problems
   * \note This value is obtained from the config file, and it is constant
   *       during the computation.
   * \return Kind of transfer method for multiphysics problems
   */
  unsigned short GetDynamicLoadTransfer(void) const { return dynamicLoadTransfer; }

  /*!
   * \brief Get the penalty weight value for the objective function.
   * \return  Penalty weight value for the reference geometry objective function.
   */
  su2double GetRefGeomPenalty(void) const { return refGeomPenalty; }

  /*!
   * \brief Get the penalty weight value for the objective function.
   * \return  Penalty weight value for the reference geometry objective function.
   */
  su2double GetTotalDVPenalty(void) const { return dvPenalty; }

  /*!
   * \brief Get the maximum allowed VM stress and KS exponent for the stress penalty objective function.
   */
  array<su2double, 2> GetStressPenaltyParam(void) const { return stressPenaltyParam; }

  /*!
   * \brief Get whether a predictor is used for FSI applications.
   * \return Bool: determines if predictor is used or not
   */
  bool GetPredictor(void) const { return predictor; }

  /*!
   * \brief Get the order of the predictor for FSI applications.
   * \return Order of predictor
   */
  unsigned short GetPredictorOrder(void) const { return predOrder; }

  /*!
   * \brief Get boolean for using Persson's shock capturing method in Euler flow DG-FEM
   * \return Boolean for using Persson's shock capturing method in Euler flow DG-FEM
   */
  bool GetEulerPersson(void) const { return eulerPersson; }

  /*!
   * \brief Set boolean for using Persson's shock capturing method in Euler flow DG-FEM
   * \param[in] valEulerPersson - Boolean for using Persson's shock capturing method in Euler flow DG-FEM
   */
  void SetEulerPersson(bool valEulerPersson) { eulerPersson = valEulerPersson; }

  /*!
   * \brief Get whether a relaxation parameter is used for FSI applications.
   * \return Bool: determines if relaxation parameter  is used or not
   */
  bool GetRelaxation(void) const { return relaxation; }

  /*!
   * \brief Check if the simulation we are running is a FSI simulation
   * \return Value of the physical time in an unsteady simulation.
   */
  bool GetFSISimulation(void) const { return fsiProblem || (nMarkerFluidLoad > 0); }

  /*!
   * \brief Set that the simulation we are running is a multizone simulation
   * \param[in] mzProblem - boolean that determines is Multizone_Problem is true/false.
   */
  void SetMultizoneProblem(bool mzProblem) { multizoneProblem = mzProblem; }

  /*!
   * \brief Get whether the simulation we are running is a multizone simulation
   * \return Multizone_Problem - boolean that determines is Multizone_Problem is true/false.
   */
  bool GetMultizoneProblem(void) const { return multizoneProblem; }

  /*!
   * \brief Get the ID for the FEA region that we want to compute the gradient for using direct differentiation
   * \return ID
   */
  unsigned short GetnIDDV(void) const { return nIDDV; }

  /*!
   * \brief Check if we want to apply an incremental load to the nonlinear structural simulation
   * \return <code>TRUE</code> means that the load is to be applied in increments.
   */
  bool GetIncrementalLoad(void) const { return incrementalLoad; }

  /*!
   * \brief Get the number of increments for an incremental load.
   * \return Number of increments.
   */
  unsigned long GetNumberIncrements(void) const { return incLoadNincrements; }

  /*!
   * \brief Get the value of the criteria for applying incremental loading.
   * \return Value of the log10 of the residual.
   */
  su2double GetIncLoadCriteria(unsigned short var) const { return incCrit[var]; }

  /*!
   * \brief Get the relaxation method chosen for the simulation
   * \return Value of the relaxation method
   */
  BgsRelaxation GetRelaxationMethodBGS(void) const { return kindBGSRelaxMethod; }

  /*!
   * \brief Get the kind of Riemann solver for the DG method (FEM flow solver).
   * \note This value is obtained from the config file, and it is constant during the computation.
   * \return Kind of Riemann solver for the DG method (FEM flow solver).
   */
  UPWIND GetRiemannSolverFEM(void) const { return riemannSolverFEM; }

  /*!
   * \brief Get the factor applied during quadrature of straight elements.
   * \return The specified straight element quadrature factor.
   */
  su2double GetQuadratureFactorStraight(void) const { return quadratureFactorStraight; }

  /*!
   * \brief Get the factor applied during quadrature of curved elements.
   * \return The specified curved element quadrature factor.
   */
  su2double GetQuadratureFactorCurved(void) const { return quadratureFactorCurved; }

  /*!
   * \brief Get the factor applied during time quadrature for ADER-DG.
   * \return The specified ADER-DG time quadrature factor.
   */
  su2double GetQuadratureFactorTimeADERDG(void) const { return quadratureFactorTimeADERDG; }

  /*!
   * \brief Function to make available the multiplication factor theta of the
   *        symmetrizing terms in the DG discretization of the viscous terms.
   * \return The specified factor for the DG discretization.
   */
  su2double GetThetaInteriorPenaltyDGFEM(void) const { return thetaInteriorPenaltyDGFEM; }

  /*!
   * \brief Function to make available the matrix size in vectorization in
            order to optimize the gemm performance.
   * \return The matrix size in this direction.
   */
  unsigned short GetSizeMatMulPadding(void) const { return sizeMatMulPadding; }

  /*!
   * \brief Function to make available whether or not the entropy must be computed.
   * \return The boolean whether or not the entropy must be computed.
   */
  bool GetComputeEntropy(void) const { return computeEntropy; }

  /*!
   * \brief Function to make available whether or not the lumped mass matrix
            must be used for steady computations.
   * \return The boolean whether or not to use the lumped mass matrix.
   */
  bool GetUseLumpedMassMatrixDGFEM(void) const { return useLumpedMassMatrixDGFEM; }

  /*!
   * \brief Function to make available whether or not only the exact Jacobian
   *        of the spatial discretization must be computed.
   * \return The boolean whether or not the Jacobian must be computed.
   */
  bool GetJacobianSpatialDiscretizationOnly(void) const { return jacobianSpatialDiscretizationOnly; }

  /*!
   * \brief Get the interpolation method used for matching between zones.
   */
  InterfaceInterpolator GetKindInterpolation(void) const { return kindInterpolation; }

  /*!
   * \brief Get option of whether to use conservative interpolation between zones.
   */
  bool GetConservativeInterpolation(void) const { return conservativeInterpolation && GetStructuralProblem(); }

  /*!
   * \brief Get the basis function to use for radial basis function interpolation for FSI.
   */
  RadialBasis GetKindRadialBasisFunction(void) const { return kindRadialBasisFunction; }

  /*!
   * \brief Get option of whether to use polynomial terms in Radial Basis Function interpolation.
   */
  bool GetRadialBasisFunctionPolynomialOption(void) const { return radialBasisFunctionPolynomialOption; }

  /*!
   * \brief Get the basis function radius to use for radial basis function interpolation for FSI.
   */
  su2double GetRadialBasisFunctionParameter(void) const { return radialBasisFunctionParameter; }

  /*!
   * \brief Get the tolerance used to prune the interpolation matrix (making it sparser).
   */
  su2double GetRadialBasisFunctionPruneTol(void) const { return radialBasisFunctionPruneTol; }

  /*!
   * \brief Get the number of donor points to use in Nearest Neighbor interpolation.
   */
  unsigned short GetNumNearestNeighbors(void) const { return numNearestNeighbors; }

  /*!
   * \brief Get the kind of inlet face interpolation function to use.
   */
  inline InletSpanwiseInterp GetKindInletInterpolationFunction(void) const { return kindInletInterpolationFunction; }

  /*!
   * \brief Get the kind of inlet face interpolation data type.
   */
  inline InletInterpType GetKindInletInterpolationType(void) const { return kindInletInterpolationType; }

  /*!
   * \brief Get whether to print inlet interpolated data or not.
   */
  bool GetPrintInletInterpolatedData(void) const { return printInletInterpolatedData; }

  /*!
   * \brief Get the amount of eigenvalue perturbation to be done
   * \return Value of the uq_delta_b parameter
   */
  su2double GetUQDeltaB(void) const { return uqDeltaB; }

  /*!
   * \brief Get the kind of eigenspace perturbation to be done
   * \return Value of the eig_val_comp
   */
  unsigned short GetEigValComp(void) const { return eigValComp; }

  /*!
   * \brief Get the underelaxation factor
   * \return Value of the uq_urlx parameter
   */
  su2double GetUQURLX(void) const { return uqUrlx; }

  /*!
   * \brief Get information about eigenspace perturbation
   * \return <code>TRUE</code> means eigenspace perterturbation will be used
   */
  bool GetUQPermute(void) const { return uqPermute; }

  /*!
   * \brief Get information about whether to use wall functions.
   * \return <code>TRUE</code> if wall functions are on; otherwise <code>FALSE</code>.
   */
  bool GetWallFunctions(void) const { return wallFunctions; }

  /*!
   * \brief Get the AD support.
   */
  bool GetADMode(void) const { return adMode; }

  /*!
   * \brief Set the maximum velocity^2 in the domain for the incompressible preconditioner.
   * \param[in] Value of the maximum velocity^2 in the domain for the incompressible preconditioner.
   */
  void SetMaxVel2(su2double valMaxVel2) { maxVel2 = valMaxVel2; }

  /*!
   * \brief Get the maximum pressure (pmax - pmin) in the domain.
   * \return Value of the maximum pressure in the domain.
   */
  su2double GetRangePressure(int minmax) const { return rangePressure[minmax]; }

  /*!
   * \brief Set the maximum pressure in the domain.
   * \param[in] Value of the maximum pressure in the domain.
   */
  void SetRangePressure(su2double dpMin, su2double dpMax) {
    rangePressure[0] = dpMin;
    rangePressure[1] = dpMax;
  }

  /*!
   * \brief Get the maximum velocity^2 in the domain for the incompressible preconditioner.
   * \return Value of the maximum velocity^2 in the domain for the incompressible preconditioner.
   */
  su2double GetMaxVel2(void) const { return maxVel2; }

  /*!
   * \brief Set the sum of the bandwidth for writing binary restarts (to be averaged later).
   * \param[in] Sum of the bandwidth for writing binary restarts.
   */
  void SetRestartBandwidthAgg(su2double restartBandwidthSum) { restartBandwidthAgg = restartBandwidthSum; }

  /*!
   * \brief Set the sum of the bandwidth for writing binary restarts (to be averaged later).
   * \return Sum of the bandwidth for writing binary restarts.
   */
  su2double GetRestartBandwidthAgg(void) const { return restartBandwidthAgg; }

  /*!
   * \brief Get the Kind of Hybrid RANS/LES.
   * \return Value of Hybrid RANS/LES method.
   */
  unsigned short GetKindHybridRANSLES(void) const { return kindHybridRANSLES; }

  /*!
   * \brief Get if the LES mode must be enforced.
   * \return TRUE if LES is enforced.
   */
  bool GetEnforceLES(void) const { return enforceLES; }

  /*!
   * \brief Get the LES Filter Width.
   * \return Value of LES Filter Width.
   */
  su2double GetLESFilterWidth(void) const { return lesFilterWidth; }

  /*!
   * \brief Get the Kind of Roe Low Dissipation Scheme for Unsteady flows.
   * \return Value of Low dissipation approach.
   */
  unsigned short GetKindRoeLowDiss(void) const { return kindRoeLowDiss; }

  /*!
   * \brief Get the Stochastic BackScatter (SBS) model parameters.
   * \return SBS model parameters.
   */
  const CStochBackScatParam& GetSBSParam(void) const { return sbsParam; }

  /*!
   * \brief Get the DES Constant.
   * \return Value of DES constant.
   */
  su2double GetConstDES(void) const { return constDES; }

  /*!
   * \brief Get the type of tape that will be checked in a tape debug run.
   */
  CheckTapeType GetADCheckTapeType(void) const { return adCheckTapeType; }

  /*!
   * \brief Get the type of variables that will be checked for in a tape debug run.
   */
  CheckTapeVariables GetADCheckTapeVariables(void) const { return adCheckTapeVariables; }

  /*!
   * \brief Get if AD preaccumulation should be performed.
   */
  bool GetADPreaccumulation(void) const { return adPreaccumulation; }

  /*!
   * \brief Get the heat equation.
   * \return YES if weakly coupled heat equation for inc. flow is enabled.
   */
  bool GetWeaklyCoupledHeat(void) const { return weaklyCoupledHeat; }

  /*!
   * \brief Get the CHT couling method.
   * \return Kind of the method.
   */
  ChtCoupling GetKindCHTCoupling() const { return kindCHTCoupling; }

  /*!
   * \brief Check if values passed to the BC_HeatFlux-Routine are already integrated.
   * \return YES if the passed values is the integrated heat flux over the marker's surface.
   */
  bool GetIntegratedHeatFlux() const { return integratedHeatFlux; }

  /*!
   * \brief Get Compute Average.
   * \return YES if start computing averages
   */
  bool GetComputeAverage(void) const { return computeAverage; }

  /*!
   * \brief Get the verification solution.
   * \return The verification solution to be used.
   */
  VerificationSolution GetVerificationSolution(void) const { return kindVerificationSolution; }

  /*!
   * \brief Get topology optimization.
   */
  bool GetTopologyOptimization(void) const { return topologyOptimization; }

  /*!
   * \brief Get name of output file for topology optimization derivatives.
   */
  string GetTopologyOptimFileName(void) const { return topOptimOutputFile; }

  /*!
   * \brief Get exponent for density-based stiffness penalization.
   */
  su2double GetSIMPExponent(void) const { return simpExponent; }

  /*!
   * \brief Get lower bound for density-based stiffness penalization.
   */
  su2double GetSIMPMinStiffness(void) const { return simpMinimumStiffness; }

  /*!
   * \brief Number of kernels to use in filtering the design density field.
   */
  unsigned short GetTopologyOptimNumKernels(void) const { return topOptimNKernel; }

  /*!
   * \brief Get the i'th kernel to use, its parameter, and the radius.
   */
  void GetTopologyOptimKernel(const unsigned short iKernel, EnumFilterKernel& type, su2double& param,
                              su2double& radius) const {
    type = topOptimKernels[iKernel];
    param = topOptimKernelParams[iKernel];
    radius = topOptimFilterRadius[iKernel];
  }

  /*!
   * \brief Get the maximum "logical radius" (degree of neighborhood) to consider in the neighbor search.
   */
  unsigned short GetTopologySearchLimit(void) const { return topOptimSearchLim; }

  /*!
   * \brief Get the type and parameter for the projection function used in topology optimization
   */
  void GetTopologyOptimProjection(EnumProjectionFunction& type, su2double& param) const {
    type = topOptimProjType;
    param = topOptimProjParam;
  }

  /*!
   * \brief Get the filenames of the individual config files
   * \return File name of the config file for zone "index"
   */
  string GetConfigFilename(unsigned short index) const { return configFilenames[index]; }

  /*!
   * \brief Get the number of config files
   * \return Number of config filenames in CONFIG_LIST
   */
  unsigned short GetnConfigFiles(void) const { return nConfigFiles; }

  /*!
   * \brief Check if the multizone problem is solved for time domain.
   * \return YES if time-domain is considered.
   */
  bool GetTimeDomain(void) const { return timeDomain; }

  /*!
   * \brief Get the number of inner iterations
   * \return Number of inner iterations on each multizone block
   */
  unsigned long GetnInnerIter(void) const { return nInnerIter; }

  /*!
   * \brief Get the number of outer iterations
   * \return Number of outer iterations for the multizone problem
   */
  unsigned long GetnOuterIter(void) const { return nOuterIter; }

  /*!
   * \brief Get the number of time iterations
   * \return Number of time steps run
   */
  unsigned long GetnTimeIter(void) const { return nTimeIter; }

  /*!
   * \brief Set the number of time iterations
   * \param[in] iter - Number of time steps run
   */
  void SetnTimeIter(unsigned long iter) { nTimeIter = iter; }

  /*!
   * \brief Get the restart iteration
   * \return Iteration for the restart of multizone problems
   */
  unsigned long GetRestartIter(void) const { return restartIter; }

  /*!
   * \brief Get the time step for multizone problems
   * \return Time step for multizone problems, it is set on all the zones
   */
  su2double GetTimeStep(void) const { return timeStep; }

  /*!
   * \brief Get the maximum simulation time for time-domain problems
   * \return Simulation time for multizone problems, it is set on all the zones
   */
  su2double GetMaxTime(void) const { return maxTime; }

  /*!
   * \brief Get the level of MPI communications to be performed.
   * \return Level of MPI communications.
   */
  unsigned short GetCommLevel(void) const { return commLevel; }

  /*!
   * \brief Check if the mesh read supports multiple zones.
   * \return YES if multiple zones can be contained in the mesh file.
   */
  bool GetMultizoneMesh(void) const { return multizoneMesh; }

  /*!
   * \brief Check if the mesh read supports multiple zones.
   * \return YES if multiple zones can be contained in the mesh file.
   */
  bool GetMultizoneResidual(void) const { return multizoneResidual; }

  /*!
   * \brief Get the Kind of Radiation model applied.
   * \return Kind of radiation model used.
   */
  RadiationModel GetKindRadiationModel(void) const { return kindRadiation; }

  /*!
   * \brief Get the Kind of P1 initialization method applied.
   * \return Kind of P1 initialization method used.
   */
  P1Init GetKindP1Init(void) const { return kindP1Init; }

  /*!
   * \brief Get the value of the absorption coefficient of the medium.
   * \return Value of the absorption coefficient of the medium.
   */
  su2double GetAbsorptionCoeff(void) const { return absorptionCoeff; }

  /*!
   * \brief Get the value of the scattering coefficient of the medium.
   * \return Value of the scattering coefficient of the medium.
   */
  su2double GetScatteringCoeff(void) const { return scatteringCoeff; }

  /*!
   * \brief Get the wall emissivity at a boundary.
   * \param[in] valMarker - Index corresponding to the boundary.
   * \return The wall emissivity.
   */
  su2double GetWallEmissivity(const string& valMarker) const;

  /*!
   * \brief Get if boundary is strong or weak.
   * \param[in] valMarker - Index corresponding to the boundary.
   * \return true if strong BC.
   */
  bool GetMarkerStrongBC(const string& valMarker) const;

  /*!
   * \brief Get the value of the CFL condition for radiation solvers.
   * \return Value of the CFL condition for radiation solvers.
   */
  su2double GetCFLRad(void) const { return cflRad; }

  /*!
   * \brief Determines if radiation needs to be incorporated to the analysis.
   * \return Radiation boolean
   */
  bool AddRadiation(void) const { return radiation; }

  /*!
   * \brief Check if the convergence history of each individual zone is written to screen
   * \return YES if the zone convergence history of each individual zone must be written to screen
   */
  bool GetWrtZoneConv(void) const { return wrtZoneConv; }

  /*!
   * \brief Check if the convergence history of each individual zone is written to file
   * \return YES if the zone convergence history of each individual zone must be written to file
   */
  bool GetWrtZoneHist(void) const { return wrtZoneHist; }

  /*!
   * \brief Check if the special output is written
   * \return YES if the special output is written.
   */
  bool GetSpecialOutput(void) const { return specialOutput; }

  /*!
   * \brief Check if the forces breakdown file is written
   * \return YES if the forces breakdown file is written.
   */
  bool GetWrtForcesBreakdown(void) const { return wrtForcesBreakdown; }

  /*!
   * \brief Get the number of grid points in the analytic RECTANGLE or BOX grid in the specified coordinate direction.
   * \return Number of grid points in the analytic RECTANGLE or BOX grid in the specified coordinate direction.
   */
  short GetMeshBoxSize(unsigned short iDim) const { return meshBoxSize[iDim]; }

  /*!
   * \brief Get the length of the analytic RECTANGLE or BOX grid in the specified coordinate direction.
   * \return Length the analytic RECTANGLE or BOX grid in the specified coordinate direction.
   */
  su2double GetMeshBoxLength(unsigned short iDim) const { return meshBoxLength[iDim]; }

  /*!
   * \brief Get the offset from 0.0 of the analytic RECTANGLE or BOX grid in the specified coordinate direction.
   * \return Offset from 0.0 the analytic RECTANGLE or BOX grid in the specified coordinate direction.
   */
  su2double GetMeshBoxOffset(unsigned short iDim) const { return meshBoxOffset[iDim]; }

  /*!
   * \brief Get the polynomial degree of the FEM solution for the analytic RECTANGLE or BOX.
   * \return The polynomial degree of the FEM solution.
   */
  unsigned short GetMeshBoxPSolFEM(void) const { return meshBoxPSolFEM; }

  /*!
   * \brief Get the number of screen output variables requested (maximum 6)
   */
  unsigned short GetnScreenOutput(void) const { return nScreenOutput; }

  /*!
   * \brief Get the screen output field iField
   */
  string GetScreenOutputField(unsigned short iField) const { return screenOutput[iField]; }

  /*!
   * \brief Get the number of history output variables requested
   */
  unsigned short GetnHistoryOutput(void) const { return nHistoryOutput; }

  /*!
   * \brief Get the history output field iField
   */
  string GetHistoryOutputField(unsigned short iField) const { return historyOutput[iField]; }

  /*!
   * \brief Get the number of history output variables requested
   */
  unsigned short GetnVolumeOutput(void) const { return nVolumeOutput; }

  /*!
   * \brief Get the history output field iField
   */
  string GetVolumeOutputField(unsigned short iField) const { return volumeOutput[iField]; }

  /*!
   * \brief Get the convergence fields for monitoring
   * \param[in] iField - Index of the field
   * return Field name for monitoring convergence
   */
  string GetConvField(unsigned short iField) const { return convField[iField]; }

  /*!
   * \brief Get functional that is going to be used to evaluate the convergence of the windowed time average of the
   * unsteady problem. \param[in] iField - Index of the field \return Field name for monitoring convergence
   */
  string GetWndConvField(unsigned short iField) const { return wndConvField[iField]; }

  /*!
   * \brief Get the number of iterations that are considered in the Cauchy convergence criteria for the windowed time
   * average of the unsteady problem. \return Number of elements in the Cauchy criteria windowed time average of the
   * unsteady problem.
   */
  unsigned short GetWndCauchyElems(void) const { return wndCauchyElems; }

  /*!
   * \brief Get the value of convergence criteria for the Cauchy method for the time averaged
   *        windowed objective functions for unsteady flows
   * \return Value of the convergence criteria.
   */
  su2double GetWndCauchyEps(void) const { return wndCauchyEps; }

  /*!
   * \brief Get the number of iterations that are not considered in the convergence criteria for the windowed average
   * output function \return Number of iterations before starting with the convergence criteria for the windowed average
   * output function.
   */
  unsigned long GetWndStartConvIter(void) const { return wndStartConvIter; }

  /*!
   * \brief Get the boolean value, whether the the Cauchy method for the time averaged
   *        windowed objective functions for unsteady flows is used or not.
   * \return Boolean value, if the criterion is used.
   */
  bool GetWndCauchyCrit(void) const { return wndCauchyCrit; }

  /*!
   * \brief Get the number of convergence monitoring fields for time convergence monitoring.
   * return Number of convergence monitoring fields.
   */
  unsigned short GetnWndConvField() const { return nWndConvField; }

  /*!
   * \brief Get the number of convergence monitoring fields for inner convergence monitoring.
   * return Number of convergence monitoring fields.
   */
  unsigned short GetnConvField() const { return nConvField; }

  /*!
   * \brief Set the start time to track a phase of the code (preprocessing, compute, output).
   * \param[in] Value of the start time to track a phase of the code.
   */
  void SetStartTime(su2double starttime) { startTime = starttime; }

  /*!
   * \brief Get the start time to track a phase of the code (preprocessing, compute, output).
   * \return Value of the start time to track a phase of the code.
   */
  su2double GetStartTime() const { return startTime; }

  /*!
   * \brief GetHistory_Wrt_Freq_Inner
   * \return
   */
  unsigned long GetHistoryWrtFreq(unsigned short iter) const { return historyWrtFreq[iter]; }

  /*!
   * \brief SetHistory_Wrt_Freq_Inner
   * \param[in] iter: index for Time (0), Outer (1), or Inner (2) iterations
   * \param[in] nIter: Number of iterations
   */
  void SetHistoryWrtFreq(unsigned short iter, unsigned long nIter) { historyWrtFreq[iter] = nIter; }

  /*!
   * \brief GetScreen_Wrt_Freq_Inner
   * \param[in] iter: index for Time (0), Outer (1), or Inner (2) iterations
   * \return
   */
  unsigned long GetScreenWrtFreq(unsigned short iter) const { return screenWrtFreq[iter]; }

  /*!
   * \brief SetScreen_Wrt_Freq_Inner
   * \param[in] iter: index for Time (0), Outer (1), or Inner (2) iterations
   * \param[in] nIter: Number of iterations
   */
  void SetScreenWrtFreq(unsigned short iter, unsigned long nIter) { screenWrtFreq[iter] = nIter; }

  /*!
   * \brief GetVolumeOutputFiles
   */
  const OutputType* GetVolumeOutputFiles() const { return volumeOutputFiles; }

  /*!
   * \brief GetnVolumeOutputFiles
   */
  unsigned short GetnVolumeOutputFiles() const { return nVolumeOutputFiles; }

  /*!
   * \brief GetnVolumeOutputFrequencies
   */
  unsigned short GetnVolumeOutputFrequencies() const { return nVolumeOutputFrequencies; }

  /*!
   * \brief GetVolumeOutputFrequency
   * \param[in] iFile: index of file number for which the writing frequency needs to be returned.
   */
  unsigned long GetVolumeOutputFrequency(unsigned short iFile) const { return volumeOutputFrequencies[iFile]; }

  /*!
   * \brief Get the desired factorization frequency for PaStiX
   * \return Number of calls to 'Build' that trigger re-factorization.
   */
  unsigned long GetPastixFactFreq(void) const { return pastixFactFreq; }

  /*!
   * \brief Get the desired level of verbosity for PaStiX
   * \return 0 - Quiet, 1 - During factorization and cleanup, 2 - Even more detail.
   */
  unsigned short GetPastixVerbLvl(void) const { return pastixVerbLvl; }

  /*!
   * \brief Get the desired level of fill for the PaStiX ILU
   * \return Level of fill.
   */
  unsigned short GetPastixFillLvl(void) const { return pastixFillLvl; }

  /*!
   * \brief Check if an option is present in the config file
   * \param[in] - Name of the option
   * \return <TRUE> if option was set in the config file
   */
  bool OptionIsSet(string option) const { return allOptions.find(option) == allOptions.end(); }

  /*!
   * \brief Get the name of the current case
   * \return the case name
   */
  const string& GetCaseName() const { return caseName; }

  /*!
   * \brief Get the number of threads per rank to use for ILU and LU_SGS preconditioners.
   * \return Number of threads per rank.
   */
  unsigned long GetLinearSolverPrecThreads(void) const { return linearSolverPrecThreads; }

  /*!
   * \brief Get the size of the edge groups colored for OpenMP parallelization of edge loops.
   */
  unsigned long GetEdgeColoringGroupSize(void) const { return edgeColorGroupSize; }

  /*!
   * \brief Check if the discrete adjoint is allowed to relax the coloring, that is, allow smaller edge color group
   * sizes and allow more colors.
   */
  bool GetEdgeColoringRelaxDiscAdj() const { return edgeColoringRelaxDiscAdj; }

  /*!
   * \brief Get the number of concurrent BFS fronts used to build the RCM reordering, see SetRCM_Ordering.
   */
  unsigned short GetRCMNumSeeds(void) const { return rcmNumSeeds; }

  /*!
   * \brief Get the ParMETIS load balancing tolerance.
   */
  passivedouble GetParMETISTolerance() const { return SU2_TYPE::GetValue(parMETISTolerance); }

  /*!
   * \brief Get the ParMETIS load balancing weight for points.
   */
  long GetParMETISPointWeight() const { return parMETISPointWgt; }

  /*!
   * \brief Get the ParMETIS load balancing weight for edges
   */
  long GetParMETISEdgeWeight() const { return parMETISEdgeWgt; }

  /*!
   * \brief Find the marker index (if any) that is part of a given interface pair.
   * \param[in] iInterface - Number of the interface pair being tested, starting at 0.
   * \return -1 if (on this mpi rank) the zone defined by config is not part of the interface.
   */
  short FindInterfaceMarker(unsigned short iInterface) const;

  /*!
   * \brief Find the marker index (if any) that is part of a mixing plane interface pair.
   * \param[in] nMarker - Number of the marker in a zone being tested, starting at 0.
   * \return value > 1 if (on this mpi rank) the zone defined by config is part of the mixing plane.
   */
  short FindMixingPlaneInterfaceMarker(unsigned short nMarker, unsigned short iMarkerInt) const;

  /*!
   * \brief Get whether or not to save solution data to libROM.
   * \return True if specified in config file.
   */
  bool GetSaveLibROM(void) const { return libROM; }

  /*!
   * \brief Get the name of the file for libROM to save.
   * \return Filename prefix for libROM to save to (default: "su2").
   */
  string GetlibROMbaseFileName(void) const { return libROMbaseFileName; }

  /*!
   * \brief Static or incremental toggle for POD basis generation type.
   * \return Type of POD generation type
   */
  PodKind GetKindPODBasis(void) const { return podBasisGen; }

  /*!
   * \brief Get maximum number of POD basis dimensions (default: 100).
   * \return Maximum number of POD basis vectors.
   */
  unsigned short GetMaxBasisDim(void) const { return maxBasisDim; }

  /*!
   * \brief Get frequency of unsteady time steps to save (default: 1).
   * \return Save frequency for unsteady time steps.
   */
  unsigned short GetRomSaveFreq(void) const { return romSaveFreq; }

  /*!
   * \brief Check if the gradient smoothing is active
   * \return true means that smoothing is applied to the sensitivities
   */
  bool GetSmoothGradient(void) const { return smoothGradient; }

  /*!
   * \brief Gets the factor epsilon in front of the Laplace term
   * \return epsilon
   */
  su2double GetSmoothingEps1(void) const { return smoothingEps1; }

  /*!
   * \brief Gets the factor zeta in front of the identity term
   * \return zeta
   */
  su2double GetSmoothingEps2(void) const { return smoothingEps2; }

  /*!
   * \brief Check if we split in the dimensions
   * \return true means that smoothing is for each dimension separate
   */
  bool GetSmoothSepDim(void) const { return smoothSepDim; }

  /*!
   * \brief Check if we assemble the operator on the surface
   * \return true means that smoothing is done on the surface level
   */
  bool GetSmoothOnSurface(void) const { return smoothOnSurface; }

  /*!
   * \brief Check if we use zero Dirichlet boundarys on the bound of the surface
   * \return true means that we use zero Dirichlet boundary
   */
  bool GetDirichletSurfaceBound(void) const { return smoothDirichletSurfaceBound; }

  /*!
   * \brief The modus of operation for the Sobolev solver
   * \return returns on what level we operate
   */
  EnumSobolevModus GetSobMode(void) const { return smoothNumMode; }

  /*!
   * \brief Get the name of the file with the hessian of the objective function.
   * \return Name of the file with the hessian of the objective function.
   */
  string GetObjFuncHessFileName(void) const { return objFuncHessFileName; }

  /*!
   * \brief Get min error of the linear solver for the gradient smoothing.
   * \return Min error of the linear solver for the gradient smoothing.
   */
  su2double GetGradLinearSolverError(void) const { return gradLinearSolverError; }

  /*!
   * \brief Get the kind of solver for the gradient smoothing.
   * \return Numerical solver for the gradient smoothing.
   */
  unsigned short GetKindGradLinearSolver(void) const { return kindGradLinearSolver; }

  /*!
   * \brief Get the kind of preconditioner for the gradient smoothing.
   * \return Numerical preconditioner for the gradient smoothing.
   */
  unsigned short GetKindGradLinearSolverPrec(void) const { return kindGradLinearSolverPrec; }

  /*!
   * \brief Get max number of iterations of the for the gradient smoothing.
   * \return Max number of iterations of the linear solver for the gradient smoothing.
   */
  unsigned long GetGradLinearSolverIter(void) const { return gradLinearSolverIter; }

  /*!
   * \brief Get parsed SST option data structure.
   * \return SST option data structure.
   */
  SSTParsedOptions GetSSTParsedOptions() const { return sstParsedOptions; }

  /*!
   * \brief Get parsed SA option data structure.
   * \return SA option data structure.
   */
  SAParsedOptions GetSAParsedOptions() const { return saParsedOptions; }

  /*!
   * \brief Get parsed LM option data structure.
   * \return LM option data structure.
   */
  LMParsedOptions GetLMParsedOptions() const { return lmParsedOptions; }

  /*!
   * \brief Get rough-wall boundary conditions for SST.
   */
  RoughsstModel GetKindRoughSSTModel() const { return kindRoughSSTModel; }

  /*!
   * \brief Get parsed option data structure for data-driven fluid model.
   * \return option data structure for data-driven fluid model.
   */
  const DataDrivenFluidParsedOptions& GetDataDrivenParsedOptions() const { return datadrivenParsedOptions; }

  /*!
   * \brief Get parsed option data structure for the flamelet fluid model.
   * \return option data structure for the flamelet fluid model.
   */
  const FluidFlameletParsedOptions& GetFlameletParsedOptions() const { return flameletParsedOptions; }

  /*!
   * \brief Get the enthalpy BC mode for the flamelet solver.
   * FLOW_MARKERS: derive enthalpy BCs from MARKER_ISOTHERMAL/MARKER_HEATFLUX/MARKER_INLET (temperature-based).
   * SPECIES_MARKERS: take enthalpy BCs directly from MARKER_WALL_SPECIES/MARKER_INLET_SPECIES.
   * \return FLAMELET_ENTHALPY_BC enum value.
   */
  FlameletEnthalpyBc GetFlameletEnthalpyBC() const { return flameletParsedOptions.enthalpyBc; }
};
