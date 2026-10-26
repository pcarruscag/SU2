/*!
 * \file option_structure.hpp
 * \brief Defines classes for referencing options for easy input in CConfig
 * \author J. Hicken, B. Tracey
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

#include "./parallelization/mpi_structure.hpp"

#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <array>
#include <map>
#include <cstdlib>
#include <algorithm>
#include <cassert>

/*!
 * \class CEmptyMap
 * \brief We use this dummy class instead of std::map when
 * we only need the enum definition and not the string to
 * enum maps, this makes compilation much faster.
 */
template <typename T, typename U>
struct CEmptyMap {
  CEmptyMap(std::initializer_list<std::pair<const T, U> >) {}
};

#ifdef ENABLE_MAPS
template <class T, class U>
using MapType = std::map<T, U>;
#define MakePair(a, b) {a, b},
#else
template <class T, class U>
using MapType = CEmptyMap<T, U>;
#define MakePair(a, b)
#endif

/*!
 * \brief Different software components of SU2
 */
enum class Su2Component {
  SU2_CFD, /*!< \brief Running the SU2_CFD software. */
  SU2_DEF, /*!< \brief Running the SU2_DEF software. */
  SU2_DOT, /*!< \brief Running the SU2_DOT software. */
  SU2_GEO, /*!< \brief Running the SU2_GEO software. */
  SU2_SOL  /*!< \brief Running the SU2_SOL software. */
};

const unsigned int EXIT_DIVERGENCE = 2; /*!< \brief Exit code (divergence). */

const unsigned int MAX_PARAMETERS = 10; /*!< \brief Maximum number of parameters for a design variable definition. */
const unsigned int MAX_NUMBER_PERIODIC = 10; /*!< \brief Maximum number of periodic boundary conditions. */
const unsigned int MAX_STRING_SIZE = 400;    /*!< \brief Maximum size of a generic string. */
const unsigned int MAX_NUMBER_FFD = 15;      /*!< \brief Maximum number of FFDBoxes for the FFD. */
enum : unsigned int {
  MAX_SOLS = 14
}; /*!< \brief Maximum number of solutions at the same time (dimension of solution container array). */
const unsigned int MAX_TERMS =
    7; /*!< \brief Maximum number of terms in the numerical equations (dimension of solver container array). */
const unsigned int MAX_ZONES = 3;    /*!< \brief Maximum number of zones. */
const unsigned int MAX_FE_KINDS = 7; /*!< \brief Maximum number of Finite Elements. */
const unsigned int NO_RK_ITER = 0;   /*!< \brief No Runge-Kutta iteration. */

const unsigned int OVERHEAD =
    4; /*!< \brief Overhead space above nMarker when allocating space for boundary elems (MPI + periodic). */

const unsigned int MESH_0 = 0; /*!< \brief Definition of the finest grid level. */
const unsigned int MESH_1 = 1; /*!< \brief Definition of the finest grid level. */
const unsigned int ZONE_0 = 0; /*!< \brief Definition of the first grid domain. */
const unsigned int ZONE_1 = 1; /*!< \brief Definition of the second grid domain. */
const unsigned int INST_0 = 0; /*!< \brief Definition of the first instance per grid level. */

constexpr passivedouble STANDARD_GRAVITY = 9.80665; /*!< \brief Acceleration due to gravity at surface of earth. */
constexpr passivedouble UNIVERSAL_GAS_CONSTANT = 8.3144598; /*!< \brief Universal gas constant in J/(mol*K) */
constexpr passivedouble BOLTZMANN_CONSTANT = 1.3806503E-23; /*!< \brief Boltzmann's constant [J K^-1] */
constexpr passivedouble AVOGAD_CONSTANT =
    6.0221415E26; /*!< \brief Avogadro's constant, number of particles in one kmole. */
constexpr passivedouble FUND_ELEC_CHARGE_CGS =
    4.8032047E-10; /*!< \brief Fundamental electric charge in CGS units, cm^(3/2) g^(1/2) s^(-1). */
constexpr passivedouble STD_REF_TEMP = 298.15; /*!< \brief Standard reference temperature for enthalpy in Kelvin. */

/*!
 * \brief Maximum number of transported species (scalar equations of the species model).
 * \note Sizes the stack storage of the species edge-flux kernel and the static arrays of the species solver. It
 *       must not exceed the limits of the linear algebra (CSysMatrix::MAXNVAR), the multigrid and the limiters;
 *       static_asserts at those places fail to compile when it does, and name the limit to raise.
 */
constexpr unsigned short MAX_TRANSPORTED_SPECIES = 20;
constexpr passivedouble EPS = 1.0E-16;      /*!< \brief Error scale. */
constexpr passivedouble TURB_EPS = 1.0E-16; /*!< \brief Turbulent Error scale. */

constexpr passivedouble ONE2 = 0.5;        /*!< \brief One divided by two. */
constexpr passivedouble ONE3 = 1.0 / 3.0;  /*!< \brief One divided by three. */
constexpr passivedouble TWO3 = 2.0 / 3.0;  /*!< \brief Two divided by three. */
constexpr passivedouble FOUR3 = 4.0 / 3.0; /*!< \brief Four divided by three. */

constexpr passivedouble PI_NUMBER =
    3.14159265358979323846; /*!< \brief Pi number (not using M_PI to avoid Windows issues). */

constexpr passivedouble STEFAN_BOLTZMANN = 5.670367E-08; /*!< \brief Stefan-Boltzmann constant in W/(m^2*K^4). */

const int MASTER_NODE = 0; /*!< \brief Master node for MPI parallelization. */
const int SINGLE_NODE = 1; /*!< \brief There is only a node in the MPI parallelization. */
const int SINGLE_ZONE = 1; /*!< \brief There is only a zone. */

enum class CommType {
  UNSIGNED_LONG,  /*!< \brief Communication type for unsigned long. */
  LONG,           /*!< \brief Communication type for long. */
  UNSIGNED_SHORT, /*!< \brief Communication type for unsigned short. */
  FLOAT,          /*!< \brief Communication type for su2mixedfloat. */
  DOUBLE,         /*!< \brief Communication type for double. */
  PASSIVE_DOUBLE, /*!< \brief Communication type for passivedouble. */
  CHAR,           /*!< \brief Communication type for char. */
  SHORT,          /*!< \brief Communication type for short. */
  INT,            /*!< \brief Communication type for int. */
};

/*!
 * \brief Types of geometric entities based on VTK nomenclature
 */
enum GeoType {
  VERTEX = 1,        /*!< \brief VTK nomenclature for defining a vertex element. */
  LINE = 3,          /*!< \brief VTK nomenclature for defining a line element. */
  TRIANGLE = 5,      /*!< \brief VTK nomenclature for defining a triangle element. */
  QUADRILATERAL = 9, /*!< \brief VTK nomenclature for defining a quadrilateral element. */
  TETRAHEDRON = 10,  /*!< \brief VTK nomenclature for defining a tetrahedron element. */
  HEXAHEDRON = 12,   /*!< \brief VTK nomenclature for defining a hexahedron element. */
  PRISM = 13,        /*!< \brief VTK nomenclature for defining a prism element. */
  PYRAMID = 14       /*!< \brief VTK nomenclature for defining a pyramid element. */
};
constexpr unsigned short N_ELEM_TYPES = 7; /*!< \brief General output & CGNS defines. */

constexpr unsigned short N_POINTS_LINE = 2;          /*!< \brief General output & CGNS defines. */
constexpr unsigned short N_POINTS_TRIANGLE = 3;      /*!< \brief General output & CGNS defines. */
constexpr unsigned short N_POINTS_QUADRILATERAL = 4; /*!< \brief General output & CGNS defines. */
constexpr unsigned short N_POINTS_TETRAHEDRON = 4;   /*!< \brief General output & CGNS defines. */
constexpr unsigned short N_POINTS_HEXAHEDRON = 8;    /*!< \brief General output & CGNS defines. */
constexpr unsigned short N_POINTS_PYRAMID = 5;       /*!< \brief General output & CGNS defines. */
constexpr unsigned short N_POINTS_PRISM = 6;         /*!< \brief General output & CGNS defines. */
constexpr unsigned short N_POINTS_MAXIMUM =
    8; /*!< \brief Max. out of the above, used for static arrays, keep it up to date. */

constexpr unsigned short N_FACES_LINE = 1;          /*!< \brief General output & CGNS defines. */
constexpr unsigned short N_FACES_TRIANGLE = 3;      /*!< \brief General output & CGNS defines. */
constexpr unsigned short N_FACES_QUADRILATERAL = 4; /*!< \brief General output & CGNS defines. */
constexpr unsigned short N_FACES_TETRAHEDRON = 4;   /*!< \brief General output & CGNS defines. */
constexpr unsigned short N_FACES_PYRAMID = 5;       /*!< \brief General output & CGNS defines. */
constexpr unsigned short N_FACES_PRISM = 5;         /*!< \brief General output & CGNS defines. */
constexpr unsigned short N_FACES_HEXAHEDRON = 6;    /*!< \brief General output & CGNS defines. */
constexpr unsigned short N_FACES_MAXIMUM =
    6; /*!< \brief Max. out of the above, used for static arrays, keep it up to date. */

/*!
 * \brief Get the number of faces of the element.
 * \param[in] elementType - element type
 * \return number of faces
 */
inline unsigned short NFacesOfElementType(unsigned short elementType) {
  switch (elementType) {
    case LINE:
      return N_FACES_LINE;
    case TRIANGLE:
      return N_FACES_TRIANGLE;
    case QUADRILATERAL:
      return N_FACES_QUADRILATERAL;
    case TETRAHEDRON:
      return N_FACES_TETRAHEDRON;
    case HEXAHEDRON:
      return N_FACES_HEXAHEDRON;
    case PYRAMID:
      return N_FACES_PYRAMID;
    case PRISM:
      return N_FACES_PRISM;
    default:
      assert(false && "Invalid element type.");
      return 0;
  }
}

/*!
 * \brief Get the number of points of the element.
 * \param[in] elementType - element type
 * \return number of points
 */
inline unsigned short NPointsOfElementType(unsigned short elementType) {
  switch (elementType) {
    case LINE:
      return N_POINTS_LINE;
    case TRIANGLE:
      return N_POINTS_TRIANGLE;
    case QUADRILATERAL:
      return N_POINTS_QUADRILATERAL;
    case TETRAHEDRON:
      return N_POINTS_TETRAHEDRON;
    case HEXAHEDRON:
      return N_POINTS_HEXAHEDRON;
    case PYRAMID:
      return N_POINTS_PYRAMID;
    case PRISM:
      return N_POINTS_PRISM;
    default:
      assert(false && "Invalid element type.");
      return 0;
  }
}

const int CGNS_STRING_SIZE = 33; /*!< \brief Length of strings used in the CGNS format. */

/*--- Layout of the header of the native SU2 binary solution/restart format, shared by
      CSU2BinaryFileWriter and the routines that read those files so they cannot drift
      apart. The header is SU2_RESTART_HEADER_SIZE ints: a magic number, the number of
      variables, the number of points, the size in bytes of the floating point data that
      follows, and one spare.

      The 4th and 5th ints used to be the number of ints and of doubles of a metadata
      trailer (1 and 5, later 1 and 8) that the writer appended after the data. That
      trailer is no longer written (metadata goes to a separate ASCII file) and both
      ints have been 0 since, but old files in circulation still have 1 and 5 or 8
      there, which is why 1 is accepted below as meaning double precision. ---*/
const int SU2_RESTART_MAGIC_NUMBER = 535532; /*!< \brief Hex representation of "SU2". */
const int SU2_RESTART_HEADER_SIZE = 5;       /*!< \brief Number of ints in the header. */
const int SU2_RESTART_PRECISION_IDX = 3;     /*!< \brief Position of the precision field. */
const int SU2_RESTART_METADATA_IDX = 4;      /*!< \brief Position of the legacy metadata count. */
const int SU2_RESTART_MAX_METADATA = 8;      /*!< \brief Most metadata doubles a trailer ever had. */

/*!
 * \brief Size in bytes of the floating point data of a native SU2 binary solution file.
 * \param[in] precisionField - The SU2_RESTART_PRECISION_IDX entry of the file header.
 * \return 8 for double precision, 4 for single precision.
 * \note Files written before the field had this meaning have a 0 or a 1 there (see above)
 * and were always double precision.
 */
inline int GetSU2BinaryScalarSize(int precisionField) {
  if (precisionField == 0 || precisionField == 1) return static_cast<int>(sizeof(double));
  if (precisionField != static_cast<int>(sizeof(double)) && precisionField != static_cast<int>(sizeof(float))) {
    SU2_MPI::Error("Invalid floating point precision in the header of a binary SU2 solution file.", CURRENT_FUNCTION);
  }
  return precisionField;
}

/*!
 * \brief Number of metadata scalars in the trailer of a native SU2 binary solution file.
 * \param[in] precisionField - The SU2_RESTART_PRECISION_IDX entry of the file header.
 * \param[in] metadataField - The SU2_RESTART_METADATA_IDX entry of the file header.
 * \return Number of scalars of the trailer, preceded by one int (the iteration number),
 * or 0 for the files that do not have one.
 * \note Only files that still use the two ints as trailer counts have a trailer, and in
 * those the precision field is the number of trailer ints, which was always 1 (see above).
 */
inline int GetSU2BinaryMetadataSize(int precisionField, int metadataField) {
  if (precisionField != 1) return 0;
  return std::min(metadataField, SU2_RESTART_MAX_METADATA);
}

/*!
 * \brief Convert floating point data read from a native SU2 binary solution file, which
 * may have been written by a build of different precision, to the precision of this build.
 * \param[in] buffer - Raw data as read from the file, of size count*scalarSize bytes.
 * \param[in] scalarSize - Size in bytes of the scalars in the file, see GetSU2BinaryScalarSize.
 * \param[in] count - Number of scalars.
 * \param[out] data - Converted data, must not overlap with buffer.
 */
inline void SU2BinaryDataToPassive(const void* buffer, int scalarSize, unsigned long count, passivedouble* data) {
  if (scalarSize == static_cast<int>(sizeof(float))) {
    const auto* src = static_cast<const float*>(buffer);
    for (unsigned long i = 0; i < count; ++i) data[i] = src[i];
  } else {
    const auto* src = static_cast<const double*>(buffer);
    for (unsigned long i = 0; i < count; ++i) data[i] = src[i];
  }
}

const int SU2_BINARY_STRING_SIZE = 65; /*!< \brief Length of strings (e.g. marker names) used in the native
                                                    SU2 binary mesh format. Shared by CSU2BinaryMeshReaderBase
                                                    and CSU2MeshBinaryFileWriter so they cannot drift apart. */
const int SU2_CONN_SIZE =
    10;                      /*!< \brief Size of the connectivity array that is allocated for each element
                                         that we read from a mesh file in the format [[globalID vtkType n0 n1 n2 n3 n4 n5 n6 n7 n8]. */
const int SU2_CONN_SKIP = 2; /*!< \brief Offset to skip the globalID and VTK type at the start of the element
                                connectivity list for each CGNS element. */

constexpr passivedouble COLORING_EFF_THRESH =
    0.875; /*!< \brief Below this value fallback strategies are used instead. */

/*--- All temperature polynomial fits for the fluid models currently
   assume a quartic form (5 coefficients). For example,
   Cp(T) = b0 + b1*T + b2*T^2 + b3*T^3 + b4*T^4. By default, all coeffs
   are set to zero and will be properly non-dim. in the solver. ---*/
constexpr int N_POLY_COEFFS = 5; /*!< \brief Number of coefficients in temperature polynomial fits for fluid models. */

/*!
 * \brief Boolean answers
 */
enum ANSWER {
  NONE = 0,
  NO = 0, /*!< \brief Boolean definition of no. */
  YES = 1 /*!< \brief Boolean definition of yes. */
};

/*!
 * \brief Average method for marker analyze
 */
enum AverageType {
  AVERAGE_AREA = 1,    /*!< \brief Area-weighted average. */
  AVERAGE_MASSFLUX = 2 /*!< \brief Mass-flux weighted average. */
};
static const MapType<std::string, AverageType> AVERAGE_MAP = {MakePair("AREA", AVERAGE_AREA)
                                                                  MakePair("MASSFLUX", AVERAGE_MASSFLUX)};

/*!
 * \brief different solver types for the CFD component
 */
enum class MainSolver {
  NONE,              /*!< \brief Definition of no solver. */
  EULER,             /*!< \brief Definition of the Euler's solver. */
  NAVIER_STOKES,     /*!< \brief Definition of the Navier-Stokes' solver. */
  RANS,              /*!< \brief Definition of the Reynolds-averaged Navier-Stokes' (RANS) solver. */
  INC_EULER,         /*!< \brief Definition of the incompressible Euler's solver. */
  INC_NAVIER_STOKES, /*!< \brief Definition of the incompressible Navier-Stokes' solver. */
  INC_RANS,          /*!< \brief Definition of the incompressible Reynolds-averaged Navier-Stokes' (RANS) solver. */
  HEAT_EQUATION,     /*!< \brief Definition of the finite volume heat solver. */
  FEM_ELASTICITY,    /*!< \brief Definition of a FEM solver. */
  ADJ_EULER,         /*!< \brief Definition of the continuous adjoint Euler's solver. */
  ADJ_NAVIER_STOKES, /*!< \brief Definition of the continuous adjoint Navier-Stokes' solver. */
  ADJ_RANS,          /*!< \brief Definition of the continuous adjoint Reynolds-averaged Navier-Stokes' (RANS) solver. */
  TEMPLATE_SOLVER,   /*!< \brief Definition of template solver. */
  DISC_ADJ_EULER,    /*!< \brief Definition of the discrete adjoint Euler solver. */
  DISC_ADJ_RANS,     /*!< \brief Definition of the discrete adjoint Reynolds-averaged Navier-Stokes' (RANS) solver. */
  DISC_ADJ_NAVIER_STOKES, /*!< \brief Definition of the discrete adjoint Navier-Stokes' solver. */
  DISC_ADJ_INC_EULER,     /*!< \brief Definition of the discrete adjoint incompressible Euler solver. */
  DISC_ADJ_INC_RANS,      /*!< \brief Definition of the discrete adjoint incompressible Reynolds-averaged Navier-Stokes'
                             (RANS) solver. */
  DISC_ADJ_INC_NAVIER_STOKES, /*!< \brief Definition of the discrete adjoint incompressible Navier-Stokes'. */
  DISC_ADJ_HEAT,              /*!< \brief Definition of the discrete adjoint heat solver. */
  DISC_ADJ_FEM_EULER,         /*!< \brief Definition of the discrete adjoint FEM Euler solver. */
  DISC_ADJ_FEM_RANS, /*!< \brief Definition of the discrete adjoint FEM Reynolds-averaged Navier-Stokes' (RANS) solver.
                      */
  DISC_ADJ_FEM_NS,   /*!< \brief Definition of the discrete adjoint FEM Navier-Stokes' solver. */
  DISC_ADJ_FEM,      /*!< \brief Definition of the discrete adjoint FEM solver. */
  FEM_EULER,         /*!< \brief Definition of the finite element Euler's solver. */
  FEM_NAVIER_STOKES, /*!< \brief Definition of the finite element Navier-Stokes' solver. */
  FEM_RANS,          /*!< \brief Definition of the finite element Reynolds-averaged Navier-Stokes' (RANS) solver. */
  FEM_LES,           /*!< \brief Definition of the finite element Large Eddy Simulation Navier-Stokes' (LES) solver. */
  MULTIPHYSICS,
  POISSON_EQUATION,   /*!< \brief Definition of the Poisson equation solver. */
  NEMO_EULER,         /*!< \brief Definition of the NEMO Euler solver. */
  NEMO_NAVIER_STOKES, /*!< \brief Definition of the NEMO NS solver. */
};
static const MapType<std::string, MainSolver> SOLVER_MAP = {
    MakePair("NONE", MainSolver::NONE) MakePair("EULER", MainSolver::EULER)
        MakePair("NAVIER_STOKES", MainSolver::NAVIER_STOKES) MakePair("RANS", MainSolver::RANS)
            MakePair("INC_EULER", MainSolver::INC_EULER) MakePair("INC_NAVIER_STOKES", MainSolver::INC_NAVIER_STOKES)
                MakePair("INC_RANS", MainSolver::INC_RANS) MakePair("FEM_EULER", MainSolver::FEM_EULER) MakePair(
                    "FEM_NAVIER_STOKES", MainSolver::FEM_NAVIER_STOKES) MakePair("FEM_RANS", MainSolver::FEM_RANS)
                    MakePair("FEM_LES", MainSolver::FEM_LES) MakePair("NEMO_EULER", MainSolver::NEMO_EULER)
                        MakePair("NEMO_NAVIER_STOKES", MainSolver::NEMO_NAVIER_STOKES)
                            MakePair("HEAT_EQUATION", MainSolver::HEAT_EQUATION)
                                MakePair("ELASTICITY", MainSolver::FEM_ELASTICITY)
                                    MakePair("TEMPLATE_SOLVER", MainSolver::TEMPLATE_SOLVER)
                                        MakePair("MULTIPHYSICS", MainSolver::MULTIPHYSICS)};

/*!
 * \brief Different solver types for multizone problems
 */
enum class EnumMultizone {
  MZ_BLOCK_GAUSS_SEIDEL, /*!< \brief Definition of a Block-Gauss-Seidel multizone solver. */
  MZ_BLOCK_JACOBI,       /*!< \brief Definition of a Block-Jacobi solver. */
};
static const MapType<std::string, EnumMultizone> MULTIZONE_MAP = {
    MakePair("BLOCK_GAUSS_SEIDEL", EnumMultizone::MZ_BLOCK_GAUSS_SEIDEL)
        MakePair("BLOCK_JACOBI", EnumMultizone::MZ_BLOCK_JACOBI)};

/*!
 * \brief Material geometric conditions
 */
enum class StructDeformation {
  SMALL, /*!< \brief Definition of linear elastic material. */
  LARGE, /*!< \brief Definition of Neo-Hookean material. */
};
static const MapType<std::string, StructDeformation> STRUCT_MAP = {
    MakePair("SMALL_DEFORMATIONS", StructDeformation::SMALL) MakePair("LARGE_DEFORMATIONS", StructDeformation::LARGE)};

/*!
 * \brief Material model
 */
enum class StructModel {
  LINEAR_ELASTIC, /*!< \brief Definition of linear elastic material. */
  NEO_HOOKEAN,    /*!< \brief Definition of Neo-Hookean material. */
  KNOWLES,        /*!< \brief Definition of Knowles stored-energy potential */
  IDEAL_DE,       /*!< \brief Definition of ideal Dielectric Elastomer */
};
static const MapType<std::string, StructModel> MATERIAL_MAP = {
    MakePair("LINEAR_ELASTIC", StructModel::LINEAR_ELASTIC) MakePair("NEO_HOOKEAN", StructModel::NEO_HOOKEAN)
        MakePair("KNOWLES", StructModel::KNOWLES) MakePair("IDEAL_DE", StructModel::IDEAL_DE)};

/*!
 * \brief Material compressibility
 */
enum class StructCompress {
  COMPRESSIBLE,  /*!< \brief Definition of compressible material. */
  NEARLY_INCOMP, /*!< \brief Definition of nearly incompressible material. */
};
static const MapType<std::string, StructCompress> MAT_COMP_MAP = {MakePair(
    "COMPRESSIBLE", StructCompress::COMPRESSIBLE) MakePair("NEARLY_INCOMPRESSIBLE", StructCompress::NEARLY_INCOMP)};

/*!
 * \brief Type of incompressible solver
 */
enum class IncompSystem {
  DENSITY_BASED,  /*!< \brief Density-based. */
  PRESSURE_BASED, /*!< \brief Pressure-based. */
};
static const MapType<std::string, IncompSystem> INCOMP_MAP = {
    MakePair("DENSITY_BASED", IncompSystem::DENSITY_BASED) MakePair("PRESSURE_BASED", IncompSystem::PRESSURE_BASED)};

/*!
 * \brief Type of iteration
 */
enum class PBITER {
  SIMPLE,  /*!< \brief SIMPLE algorithm. */
  SIMPLEC, /*!< \brief SIMPLEC algorithm. */
};

static const MapType<std::string, PBITER> PB_ITER_MAP = {MakePair("SIMPLE", PBITER::SIMPLE)
                                                             MakePair("SIMPLEC", PBITER::SIMPLEC)};

/*!
 * \brief Types of interpolators
 */
enum class InterfaceInterpolator {
  NEAREST_NEIGHBOR,      /*!< \brief Nearest Neigbhor interpolation */
  ISOPARAMETRIC,         /*!< \brief Isoparametric interpolation, use CONSERVATIVE_INTERPOLATION=YES for conservative
                            interpolation (S.A. Brown 1997).*/
  WEIGHTED_AVERAGE,      /*!< \brief Sliding Mesh Approach E. Rinaldi 2015 */
  RADIAL_BASIS_FUNCTION, /*!< \brief Radial basis function interpolation. */
};
static const MapType<std::string, InterfaceInterpolator> INTERPOLATOR_MAP = {
    MakePair("NEAREST_NEIGHBOR", InterfaceInterpolator::NEAREST_NEIGHBOR)
        MakePair("ISOPARAMETRIC", InterfaceInterpolator::ISOPARAMETRIC)
            MakePair("WEIGHTED_AVERAGE", InterfaceInterpolator::WEIGHTED_AVERAGE)
                MakePair("RADIAL_BASIS_FUNCTION", InterfaceInterpolator::RADIAL_BASIS_FUNCTION)};

/*!
 * \brief Types of radial basis functions
 */
enum class RadialBasis {
  WENDLAND_C2,       /*!< \brief Wendland C2 radial basis function. */
  INV_MULTI_QUADRIC, /*!< \brief Inversed multi quartic biharmonic spline. */
  GAUSSIAN,          /*!< \brief Gaussian basis function. */
  THIN_PLATE_SPLINE, /*!< \brief Thin plate spline. */
  MULTI_QUADRIC,     /*!< \brief Multi quartic biharmonic spline. */
};
static const MapType<std::string, RadialBasis> RADIAL_BASIS_FUNCTION_MAP = {
    MakePair("WENDLAND_C2", RadialBasis::WENDLAND_C2) MakePair("INV_MULTI_QUADRIC", RadialBasis::INV_MULTI_QUADRIC)
        MakePair("GAUSSIAN", RadialBasis::GAUSSIAN) MakePair("THIN_PLATE_SPLINE", RadialBasis::THIN_PLATE_SPLINE)
            MakePair("MULTI_QUADRIC", RadialBasis::MULTI_QUADRIC)};

/*!
 * \brief type of radial spanwise interpolation function for the inlet face
 */
enum class InletSpanwiseInterp {
  NONE,
  LINEAR_1D,
  AKIMA_1D,
  CUBIC_1D,
};
static const MapType<std::string, InletSpanwiseInterp> INLET_SPANWISE_INTERPOLATION_MAP = {
    MakePair("NONE", InletSpanwiseInterp::NONE) MakePair("LINEAR_1D", InletSpanwiseInterp::LINEAR_1D)
        MakePair("AKIMA_1D", InletSpanwiseInterp::AKIMA_1D) MakePair("CUBIC_1D", InletSpanwiseInterp::CUBIC_1D)};

/*!
 * \brief type of radial spanwise interpolation data type for the inlet face
 */
enum class InletInterpType {
  VR_VTHETA,
  ALPHA_PHI,
};
static const MapType<std::string, InletInterpType> INLET_SPANWISE_INTERPOLATION_TYPE_MAP = {
    MakePair("VR_VTHETA", InletInterpType::VR_VTHETA) MakePair("ALPHA_PHI", InletInterpType::ALPHA_PHI)};

/*!
 * \brief types of (coupling) transfers between distinct physical zones
 */
enum EnumTransfer {
  ZONES_ARE_EQUAL = 0,         /*!< \brief Zones are equal - no transfer. */
  NO_COMMON_INTERFACE = 1,     /*!< \brief No common interface between the zones (geometrical). */
  NO_TRANSFER = 2,             /*!< \brief Zones may share a boundary, but still no coupling desired. */
  FLOW_TRACTION = 10,          /*!< \brief Flow traction coupling (between fluids and solids). */
  BOUNDARY_DISPLACEMENTS = 21, /*!< \brief Boundary displacements (between fluids and solids) */
  SLIDING_INTERFACE = 13,      /*!< \brief Sliding interface (between fluids). */
  CONSERVATIVE_VARIABLES =
      14, /*!< \brief General coupling that simply transfers the conservative variables (between same solvers). */
  MIXING_PLANE = 15,             /*!< \brief Mixing plane between fluids. */
  CONJUGATE_HEAT_FS = 16,        /*!< \brief Conjugate heat transfer (between compressible fluids and solids). */
  CONJUGATE_HEAT_WEAKLY_FS = 17, /*!< \brief Conjugate heat transfer (between incompressible fluids and solids). */
  CONJUGATE_HEAT_SF = 18,        /*!< \brief Conjugate heat transfer (between solids and compressible fluids). */
  CONJUGATE_HEAT_WEAKLY_SF = 19, /*!< \brief Conjugate heat transfer (between solids and incompressible fluids). */
  CONJUGATE_HEAT_SS = 20,        /*!< \brief Conjugate heat transfer (between two solids). */
};

/*!
 * \brief different regime modes
 */
enum class EnumRegime {
  COMPRESSIBLE = 0,   /*!< \brief Definition of compressible solver. */
  INCOMPRESSIBLE = 1, /*!< \brief Definition of incompressible solver. */
  NO_FLOW = 2
};

/*!
 * \brief different non-dimensional modes
 */
enum EnumKindNondim {
  DIMENSIONAL = 0, /*!< \brief Dimensional simulation (compressible or incompressible). */
  FREESTREAM_PRESS_EQ_ONE =
      1, /*!< \brief Non-dimensional compressible simulation with freestream pressure equal to 1.0. */
  FREESTREAM_VEL_EQ_MACH =
      2, /*!< \brief Non-dimensional compressible simulation with freestream velocity equal to Mach number. */
  FREESTREAM_VEL_EQ_ONE =
      3,              /*!< \brief Non-dimensional compressible simulation with freestream pressure equal to 1.0. */
  INITIAL_VALUES = 4, /*!< \brief Non-dimensional incompressible simulation based on intial values for external flow. */
  REFERENCE_VALUES = 5 /*!< \brief Non-dimensional incompressible simulation based on custom reference values. */
};
static const MapType<std::string, EnumKindNondim> NON_DIM_MAP = {
    MakePair("DIMENSIONAL", DIMENSIONAL) MakePair("FREESTREAM_PRESS_EQ_ONE", FREESTREAM_PRESS_EQ_ONE) MakePair(
        "FREESTREAM_VEL_EQ_MACH", FREESTREAM_VEL_EQ_MACH) MakePair("FREESTREAM_VEL_EQ_ONE", FREESTREAM_VEL_EQ_ONE)
        MakePair("INITIAL_VALUES", INITIAL_VALUES) MakePair("REFERENCE_VALUES", REFERENCE_VALUES)};

/*!
 * \brief different system of measurements
 */
enum EnumMeasurements {
  SI = 0, /*!< \brief Definition of compressible solver. */
  US = 1  /*!< \brief Definition of incompressible solver. */
};
static const MapType<std::string, EnumMeasurements> MEASUREMENTS_MAP = {MakePair("SI", SI) MakePair("US", US)};

/*!
 * \brief different types of systems
 */
enum RuntimeType {
  RUNTIME_FLOW_SYS =
      2, /*!< \brief One-physics case, the code is solving the flow equations(Euler and Navier-Stokes). */
  RUNTIME_TURB_SYS = 3,        /*!< \brief One-physics case, the code is solving the turbulence model. */
  RUNTIME_ADJFLOW_SYS = 6,     /*!< \brief One-physics case, the code is solving the adjoint equations is being solved
                                  (Euler and Navier-Stokes). */
  RUNTIME_ADJTURB_SYS = 7,     /*!< \brief One-physics case, the code is solving the adjoint turbulence model. */
  RUNTIME_MULTIGRID_SYS = 14,  /*!< \brief Full Approximation Storage Multigrid system of equations. */
  RUNTIME_FEA_SYS = 20,        /*!< \brief One-physics case, the code is solving the FEA equation. */
  RUNTIME_ADJFEA_SYS = 30,     /*!< \brief One-physics case, the code is solving the adjoint FEA equation. */
  RUNTIME_HEAT_SYS = 21,       /*!< \brief One-physics case, the code is solving the heat equation. */
  RUNTIME_ADJHEAT_SYS = 31,    /*!< \brief One-physics case, the code is solving the adjoint heat equation. */
  RUNTIME_TRANS_SYS = 22,      /*!< \brief One-physics case, the code is solving the transition model. */
  RUNTIME_RADIATION_SYS = 23,  /*!< \brief One-physics case, the code is solving the radiation model. */
  RUNTIME_ADJRAD_SYS = 24,     /*!< \brief One-physics case, the code is solving the adjoint radiation model. */
  RUNTIME_SPECIES_SYS = 25,    /*!< \brief One-physics case, the code is solving the species model. */
  RUNTIME_ADJSPECIES_SYS = 26, /*!< \brief One-physics case, the code is solving the adjoint species model. */
  RUNTIME_POISSON_SYS = 27,    /*!< \brief One-physics case, the code is solving the poisson equation. */
};

enum SolverType : const int {
  FLOW_SOL = 0,     /*!< \brief Position of the mean flow solution in the solver container array. */
  ADJFLOW_SOL = 1,  /*!< \brief Position of the continuous adjoint flow solution in the solver container array. */
  TURB_SOL = 2,     /*!< \brief Position of the turbulence model solution in the solver container array. */
  ADJTURB_SOL = 3,  /*!< \brief Position of the continuous adjoint turbulence solution in the solver container array. */
  TRANS_SOL = 4,    /*!< \brief Position of the transition model solution in the solver container array. */
  HEAT_SOL = 5,     /*!< \brief Position of the heat equation in the solution solver array. */
  ADJHEAT_SOL = 6,  /*!< \brief Position of the adjoint heat equation in the solution solver array. */
  RAD_SOL = 7,      /*!< \brief Position of the radiation equation in the solution solver array. */
  ADJRAD_SOL = 8,   /*!< \brief Position of the continuous adjoint turbulence solution in the solver container array. */
  MESH_SOL = 9,     /*!< \brief Position of the mesh solver. */
  ADJMESH_SOL = 10, /*!< \brief Position of the adjoint of the mesh solver. */
  SPECIES_SOL = 11, /*!< \brief Position of the species solver. */
  ADJSPECIES_SOL = 12, /*!< \brief Position of the adjoint of the species solver. */
  FEA_SOL = 0,         /*!< \brief Position of the Finite Element flow solution in the solver container array. */
  ADJFEA_SOL =
      1, /*!< \brief Position of the continuous adjoint Finite Element flow solution in the solver container array. */
  POISSON_SOL = 13, /*!< \brief Position of the poisson solution in the solver container array */
  TEMPLATE_SOL = 0, /*!< \brief Position of the template solution. */
};

const int CONV_TERM = 0;          /*!< \brief Position of the convective terms in the numerics container array. */
const int VISC_TERM = 1;          /*!< \brief Position of the viscous terms in the numerics container array. */
const int SOURCE_FIRST_TERM = 2;  /*!< \brief Position of the first source term in the numerics container array. */
const int SOURCE_SECOND_TERM = 3; /*!< \brief Position of the second source term in the numerics container array. */
const int CONV_BOUND_TERM = 4; /*!< \brief Position of the convective boundary terms in the numerics container array. */
const int VISC_BOUND_TERM = 5; /*!< \brief Position of the viscous boundary terms in the numerics container array. */
const int GRAD_TERM = 6;       /*!< \brief Position of the gradient smoothing terms in the numerics container array. */

const int FEA_TERM = 0; /*!< \brief Position of the finite element analysis terms in the numerics container array. */
const int DE_TERM = 1;  /*!< \brief Position of the dielectric terms in the numerics container array. */

const int MAT_NHCOMP = 2;  /*!< \brief Position of the Neo-Hookean compressible material model. */
const int MAT_IDEALDE = 3; /*!< \brief Position of the Ideal-DE material model. */
const int MAT_KNOWLES = 4; /*!< \brief Position of the Knowles material model. */

/*!
 * \brief Types of finite elements (in 1D or 2D or 3D)
 */
const int EL_LINE = 6; /*!< \brief Elements of two nodes, with second order gauss quadrature (1D). */

const int EL_TRIA = 0;  /*!< \brief Elements of three nodes (2D). */
const int EL_QUAD = 1;  /*!< \brief Elements of four nodes (2D). */
const int EL_TRIA2 = 2; /*!< \brief Elements of three nodes (2D), with second order gauss quadrature. */

const int EL_TETRA = 0;  /*!< \brief Elements of four nodes (3D). */
const int EL_HEXA = 1;   /*!< \brief Elements of eight nodes (3D). */
const int EL_PYRAM = 2;  /*!< \brief Elements of five nodes (3D). */
const int EL_PRISM = 3;  /*!< \brief Elements of six nodes (3D). */
const int EL_TETRA2 = 4; /*!< \brief Elements of four nodes, with second order gauss quadrature (3D). */
const int EL_PYRAM2 = 5; /*!< \brief Elements of five nodes, with third order gauss quadrature (3D). */

/*!
 * \brief Types of spatial discretizations
 */
enum EnumSpace {
  NO_CONVECTIVE = 0,  /*!< \brief No convective scheme is used. */
  SPACE_CENTERED = 1, /*!< \brief Space centered convective numerical method. */
  SPACE_UPWIND = 2,   /*!< \brief Upwind convective numerical method. */
  FINITE_ELEMENT = 3  /*!< \brief Finite element convective numerical method. */
};

/*!
 * \brief Types of fluid model
 */
enum EnumFluidmodel {
  STANDARD_AIR = 0,       /*!< \brief Standard air gas model. */
  IDEAL_GAS = 1,          /*!< \brief Ideal gas model. */
  VW_GAS = 2,             /*!< \brief Van Der Waals gas model. */
  PR_GAS = 3,             /*!< \brief Perfect Real gas model. */
  CONSTANT_DENSITY = 4,   /*!< \brief Constant density gas model. */
  INC_IDEAL_GAS = 5,      /*!< \brief Incompressible ideal gas model. */
  INC_IDEAL_GAS_POLY = 6, /*!< \brief Inc. ideal gas, polynomial gas model. */
  MUTATIONPP = 7,         /*!< \brief Mutation++ gas model for nonequilibrium flow. */
  SU2_NONEQ = 8,          /*!< \brief User defined gas model for nonequilibrium flow. */
  FLUID_MIXTURE = 9,      /*!< \brief Species mixture model. */
  COOLPROP = 10,          /*!< \brief Thermodynamics library. */
  FLUID_FLAMELET = 11,    /*!< \brief lookup table (LUT) method for premixed flamelets. */
  DATADRIVEN_FLUID = 12,  /*!< \brief multi-layer perceptron driven fluid model. */
  FLUID_CANTERA = 13,     /*!< \brief Reacting flows model. */
};
static const MapType<std::string, EnumFluidmodel> FLUID_MODEL_MAP = {
    MakePair("STANDARD_AIR", STANDARD_AIR) MakePair("IDEAL_GAS", IDEAL_GAS) MakePair("VW_GAS", VW_GAS) MakePair(
        "PR_GAS", PR_GAS) MakePair("CONSTANT_DENSITY", CONSTANT_DENSITY) MakePair("INC_IDEAL_GAS", INC_IDEAL_GAS)
        MakePair("INC_IDEAL_GAS_POLY", INC_IDEAL_GAS_POLY) MakePair("MUTATIONPP", MUTATIONPP)
            MakePair("SU2_NONEQ", SU2_NONEQ) MakePair("FLUID_MIXTURE", FLUID_MIXTURE) MakePair("COOLPROP", COOLPROP)
                MakePair("DATADRIVEN_FLUID", DATADRIVEN_FLUID) MakePair("FLUID_FLAMELET", FLUID_FLAMELET)
                    MakePair("FLUID_CANTERA", FLUID_CANTERA)};

/*!
 * \brief types of gas models
 */
enum EnumGasmodel {
  NO_MODEL = 0,
  ARGON = 1,
  AIR7 = 2,
  AIR21 = 3,
  O2 = 4,
  N2 = 5,
  AIR5 = 6,
  ARGON_SID = 7,
  ONESPECIES = 8
};
static const MapType<std::string, EnumGasmodel> GAS_MODEL_MAP = {
    MakePair("NONE", NO_MODEL) MakePair("ARGON", ARGON) MakePair("AIR-7", AIR7) MakePair("AIR-21", AIR21)
        MakePair("O2", O2) MakePair("N2", N2) MakePair("AIR-5", AIR5) MakePair("ARGON-SID", ARGON_SID)
            MakePair("ONESPECIES", ONESPECIES)};

/*!
 * \brief Types of interpolation methods for data-driven fluid models.
 */
enum class EnumDatadrivenMethod { LUT = 0, MLP = 1 };

static const MapType<std::string, EnumDatadrivenMethod> DATA_DRIVEN_METHOD_MAP = {
    MakePair("LUT", EnumDatadrivenMethod::LUT) MakePair("MLP", EnumDatadrivenMethod::MLP)};

/*!
 * \brief types of coefficient transport model
 */
enum class TRANSCOEFFMODEL { SUTHERLAND, WILKE, GUPTAYOS, CHAPMANN_ENSKOG };
static const MapType<std::string, TRANSCOEFFMODEL> TRANS_COEFF_MODEL_MAP = {
    MakePair("SUTHERLAND", TRANSCOEFFMODEL::SUTHERLAND) MakePair("WILKE", TRANSCOEFFMODEL::WILKE)
        MakePair("GUPTA-YOS", TRANSCOEFFMODEL::GUPTAYOS) MakePair("CHAPMANN-ENSKOG", TRANSCOEFFMODEL::CHAPMANN_ENSKOG)};

/*!
 * \brief Types of density models
 */
enum class IncDensitymodel {
  CONSTANT,   /*!< \brief Constant density. */
  BOUSSINESQ, /*!< \brief Boussinesq density model. */
  VARIABLE,   /*!< \brief Variable density model. */
  FLAMELET,   /*!< \brief Density according to flamelet manifold. */
};
static const MapType<std::string, IncDensitymodel> DENSITY_MODEL_MAP = {
    MakePair("CONSTANT", IncDensitymodel::CONSTANT) MakePair("BOUSSINESQ", IncDensitymodel::BOUSSINESQ)
        MakePair("VARIABLE", IncDensitymodel::VARIABLE) MakePair("FLAMELET", IncDensitymodel::FLAMELET)};

/*!
 * \brief Types of initialization option
 */
enum EnumInitOption {
  REYNOLDS = 0,     /*!< \brief Reynold's number initalization. */
  TD_CONDITIONS = 1 /*!< \brief Total conditions initalization. */
};
static const MapType<std::string, EnumInitOption> INIT_OPTION_MAP = {MakePair("REYNOLDS", REYNOLDS)
                                                                         MakePair("TD_CONDITIONS", TD_CONDITIONS)};

/*!
 * \brief Types of initialization of the incompressible solver.
 */
enum class InitOptionInc {
  DENSITY_INIT,       /*!< \brief Initialization with the initial density. */
  OPERATING_PRESSURE, /*!< \brief Initialization with the operating (thermodynamic) pressure. */
};
static const MapType<std::string, InitOptionInc> INIT_OPTION_INC_MAP = {MakePair(
    "DENSITY_INIT", InitOptionInc::DENSITY_INIT) MakePair("OPERATING_PRESSURE", InitOptionInc::OPERATING_PRESSURE)};

/*!
 * \brief Types of freestream specification
 */
enum class FreestreamOption {
  TEMPERATURE_FS, /*!< \brief Temperature initialization. */
  DENSITY_FS,     /*!< \brief Density initalization. */
};
static const MapType<std::string, FreestreamOption> FREE_STREAM_OPTION_MAP = {
    MakePair("TEMPERATURE_FS", FreestreamOption::TEMPERATURE_FS) MakePair("DENSITY_FS", FreestreamOption::DENSITY_FS)};

/*!
 * \brief Types of viscosity model
 */
enum class VISCOSITYMODEL {
  CONSTANT,   /*!< \brief Constant viscosity. */
  SUTHERLAND, /*!< \brief Sutherlands Law viscosity. */
  POLYNOMIAL, /*!< \brief Polynomial viscosity. */
  FLAMELET,   /*!< \brief LUT method for flamelets */
  COOLPROP,   /*!< \brief CoolProp viscosity. */
  CANTERA,    /*!< \brief Cantera viscosity. */
};
static const MapType<std::string, VISCOSITYMODEL> VISCOSITY_MODEL_MAP = {
    MakePair("CONSTANT_VISCOSITY", VISCOSITYMODEL::CONSTANT) MakePair("SUTHERLAND", VISCOSITYMODEL::SUTHERLAND)
        MakePair("POLYNOMIAL_VISCOSITY", VISCOSITYMODEL::POLYNOMIAL) MakePair("FLAMELET", VISCOSITYMODEL::FLAMELET)
            MakePair("COOLPROP", VISCOSITYMODEL::COOLPROP) MakePair("CANTERA", VISCOSITYMODEL::CANTERA)};

/*!
 * \brief Types of Mixing viscosity model
 */
enum class MIXINGVISCOSITYMODEL {
  WILKE,    /*!< \brief Wilke mixing viscosity model. */
  DAVIDSON, /*!< \brief Davidson mixing viscosity model. */
};
static const MapType<std::string, MIXINGVISCOSITYMODEL> MIXING_VISCOSITY_MODEL_MAP = {
    MakePair("WILKE", MIXINGVISCOSITYMODEL::WILKE) MakePair("DAVIDSON", MIXINGVISCOSITYMODEL::DAVIDSON)};

/*!
 * \brief Types of thermal conductivity model
 */
enum class CONDUCTIVITYMODEL {
  CONSTANT,         /*!< \brief Constant thermal conductivity. */
  CONSTANT_PRANDTL, /*!< \brief Constant Prandtl number. */
  POLYNOMIAL,       /*!< \brief Polynomial thermal conductivity. */
  FLAMELET,         /*!< \brief LUT method for flamelets */
  COOLPROP,         /*!< \brief COOLPROP thermal conductivity. */
  CANTERA,          /*!< \brief CANTERA thermal conductivity. */
};
static const MapType<std::string, CONDUCTIVITYMODEL> CONDUCTIVITY_MODEL_MAP = {
    MakePair("CONSTANT_CONDUCTIVITY", CONDUCTIVITYMODEL::CONSTANT)
        MakePair("CONSTANT_PRANDTL", CONDUCTIVITYMODEL::CONSTANT_PRANDTL) MakePair(
            "POLYNOMIAL_CONDUCTIVITY", CONDUCTIVITYMODEL::POLYNOMIAL) MakePair("FLAMELET", CONDUCTIVITYMODEL::FLAMELET)
            MakePair("COOLPROP", CONDUCTIVITYMODEL::COOLPROP) MakePair("CANTERA", CONDUCTIVITYMODEL::CANTERA)};

/*!
 * \brief Types of turbulent thermal conductivity model
 */
enum class ConductivitymodelTurb {
  NONE,             /*!< \brief No turbulent contribution to the effective thermal conductivity for RANS. */
  CONSTANT_PRANDTL, /*!< \brief Include contribution to effective conductivity using constant turbulent Prandtl number
                       for RANS. */
};
static const MapType<std::string, ConductivitymodelTurb> TURB_CONDUCTIVITY_MODEL_MAP = {MakePair(
    "NONE", ConductivitymodelTurb::NONE) MakePair("CONSTANT_PRANDTL_TURB", ConductivitymodelTurb::CONSTANT_PRANDTL)};

/*!
 * \brief types of mass diffusivity models
 */
enum class DIFFUSIVITYMODEL {
  CONSTANT_DIFFUSIVITY, /*!< \brief Constant mass diffusivity for scalar transport. */
  CONSTANT_SCHMIDT,     /*!< \brief Constant Schmidt number for mass diffusion in scalar transport. */
  UNITY_LEWIS,          /*!< \brief Unity Lewis model for mass diffusion in scalar transport. */
  CONSTANT_LEWIS,       /*!< \brief Different Lewis number model for mass diffusion in scalar transport. */
  FLAMELET,             /*!< \brief flamelet model for tabulated chemistry, diffusivity from lookup table */
  CANTERA,              /*!< \brief Mixture average diffusivity from CANTERA */
};

static const MapType<std::string, DIFFUSIVITYMODEL> DIFFUSIVITY_MODEL_MAP = {
    MakePair("CONSTANT_DIFFUSIVITY", DIFFUSIVITYMODEL::CONSTANT_DIFFUSIVITY) MakePair(
        "CONSTANT_SCHMIDT", DIFFUSIVITYMODEL::CONSTANT_SCHMIDT) MakePair("UNITY_LEWIS", DIFFUSIVITYMODEL::UNITY_LEWIS)
        MakePair("CONSTANT_LEWIS", DIFFUSIVITYMODEL::CONSTANT_LEWIS) MakePair("FLAMELET", DIFFUSIVITYMODEL::FLAMELET)
            MakePair("CANTERA", DIFFUSIVITYMODEL::CANTERA)};

/*!
 * \brief Types of unsteady mesh motion
 */
enum EnumGridmovement {
  NO_MOVEMENT = 0,         /*!< \brief Simulation on a static mesh. */
  RIGID_MOTION = 2,        /*!< \brief Simulation with rigid mesh motion (plunging/pitching/rotation). */
  ROTATING_FRAME = 8,      /*!< \brief Simulation in a rotating frame. */
  STEADY_TRANSLATION = 11, /*!< \brief Simulation in a steadily translating frame. */
  GUST = 12,               /*!< \brief Simulation on a static mesh with a gust. */
};
static const MapType<std::string, EnumGridmovement> GRID_MOVEMENT_MAP = {
    MakePair("NONE", NO_MOVEMENT) MakePair("RIGID_MOTION", RIGID_MOTION) MakePair("ROTATING_FRAME", ROTATING_FRAME)
        MakePair("STEADY_TRANSLATION", STEADY_TRANSLATION) MakePair("GUST", GUST)};

enum EnumSurfacemovement {
  DEFORMING = 1,                /*!< \brief Simulation with deformation. */
  MOVING_WALL = 2,              /*!< \brief Simulation with moving wall. */
  AEROELASTIC = 3,              /*!< \brief Simulation with aeroelastic motion. */
  AEROELASTIC_RIGID_MOTION = 4, /*!< \brief Simulation with rotation and aeroelastic motion. */
  EXTERNAL = 6,                 /*!< \brief Simulation with external motion. */
  EXTERNAL_ROTATION = 7,        /*!< \brief Simulation with external rotation motion. */
};
static const MapType<std::string, EnumSurfacemovement> SURFACE_MOVEMENT_MAP = {
    MakePair("DEFORMING", DEFORMING) MakePair("MOVING_WALL", MOVING_WALL)
        MakePair("AEROELASTIC_RIGID_MOTION", AEROELASTIC_RIGID_MOTION) MakePair("AEROELASTIC", AEROELASTIC)
            MakePair("EXTERNAL", EXTERNAL) MakePair("EXTERNAL_ROTATION", EXTERNAL_ROTATION)};

/*!
 * \brief Type of wind gusts
 */
enum EnumGustType {
  NO_GUST = 0,      /*!< \brief No gust. */
  TOP_HAT = 1,      /*!< \brief Top-hat function shaped gust  */
  SINE = 2,         /*!< \brief Sine shaped gust */
  ONE_M_COSINE = 3, /*!< \brief 1-cosine shaped gust */
  VORTEX = 4,       /*!< \brief A gust made from vortices */
  EOG = 5           /*!< \brief An extreme operating gust */
};
static const MapType<std::string, EnumGustType> GUST_TYPE_MAP = {
    MakePair("NONE", NO_GUST) MakePair("TOP_HAT", TOP_HAT) MakePair("SINE", SINE) MakePair("ONE_M_COSINE", ONE_M_COSINE)
        MakePair("VORTEX", VORTEX) MakePair("EOG", EOG)};

/*!
 * \brief Type of wind direction
 */
enum EnumGustDir {
  X_DIR = 0, /*!< \brief Gust direction-X. */
  Y_DIR = 1, /*!< \brief Gust direction-Y. */
  Z_DIR = 2  /*!< \brief Gust direction-Z. */
};
static const MapType<std::string, EnumGustDir> GUST_DIR_MAP = {MakePair("X_DIR", X_DIR) MakePair("Y_DIR", Y_DIR)
                                                                   MakePair("Z_DIR", Z_DIR)};

// If you add to ENUM_CENTERED, you must also add the option to ENUM_CONVECTIVE
/*!
 * \brief Types of centered spatial discretizations
 */
enum class CENTERED {
  NONE,    /*!< \brief No centered scheme is used. */
  JST,     /*!< \brief Jameson-Smith-Turkel centered numerical method. */
  LAX,     /*!< \brief Lax-Friedrich centered numerical method. */
  JST_MAT, /*!< \brief JST with matrix dissipation. */
  JST_KE,  /*!< \brief Kinetic Energy preserving Jameson-Smith-Turkel centered numerical method. */
  LD2,     /*!< \brief Low-Dissipation Low-Dispersion (LD2) centered scheme. */
  CDS      /*!< \brief Central Difference Scheme used for pressure based solver. */
};
static const MapType<std::string, CENTERED> CENTERED_MAP = {
    MakePair("NONE", CENTERED::NONE) MakePair("JST", CENTERED::JST) MakePair("JST_KE", CENTERED::JST_KE)
        MakePair("JST_MAT", CENTERED::JST_MAT) MakePair("LAX-FRIEDRICH", CENTERED::LAX) MakePair("LD2", CENTERED::LD2)
            MakePair("CDS", CENTERED::CDS)};

// If you add to UPWIND, you must also add the option to ENUM_CONVECTIVE
/*!
 * \brief Types of upwind spatial discretizations
 */
enum class UPWIND {
  NONE,                /*!< \brief No upwind scheme is used. */
  ROE,                 /*!< \brief Roe's upwind numerical method. */
  SCALAR_UPWIND,       /*!< \brief Scalar upwind numerical method. */
  AUSM,                /*!< \brief AUSM numerical method. */
  HLLC,                /*!< \brief HLLC numerical method. */
  SW,                  /*!< \brief Steger-Warming method. */
  MSW,                 /*!< \brief Modified Steger-Warming method. */
  TURKEL,              /*!< \brief Roe-Turkel's upwind numerical method. */
  SLAU,                /*!< \brief Simple Low-Dissipation AUSM numerical method. */
  CONVECTIVE_TEMPLATE, /*!< \brief Template for new numerical method . */
  L2ROE,               /*!< \brief L2ROE numerical method . */
  LMROE,               /*!< \brief Rieper's Low Mach ROE numerical method . */
  SLAU2,               /*!< \brief Simple Low-Dissipation AUSM 2 numerical method. */
  FDS,                 /*!< \brief Flux difference splitting upwind method (incompressible flows). */
  LAX_FRIEDRICH,       /*!< \brief Lax-Friedrich numerical method. */
  AUSMPLUSUP,          /*!< \brief AUSM+ -up numerical method (All Speed) */
  AUSMPLUSUP2,         /*!< \brief AUSM+ -up2 numerical method (All Speed) */
  AUSMPLUSM,           /*!< \breif AUSM+M numerical method. (NEMO Only)*/
  BOUNDED_SCALAR,      /*!< \brief Scalar advection numerical method. */
  UDS                  /*!< \brief Upwind Difference Scheme used for pressure based solver. */
};
static const MapType<std::string, UPWIND> UPWIND_MAP = {
    MakePair("NONE", UPWIND::NONE) MakePair("ROE", UPWIND::ROE) MakePair("TURKEL_PREC", UPWIND::TURKEL) MakePair(
        "AUSM", UPWIND::AUSM) MakePair("AUSMPLUSUP", UPWIND::AUSMPLUSUP) MakePair("AUSMPLUSUP2", UPWIND::AUSMPLUSUP2)
        MakePair("AUSMPLUSM", UPWIND::AUSMPLUSM) MakePair("SLAU", UPWIND::SLAU) MakePair("HLLC", UPWIND::HLLC)
            MakePair("SW", UPWIND::SW) MakePair("MSW", UPWIND::MSW) MakePair("SCALAR_UPWIND", UPWIND::SCALAR_UPWIND)
                MakePair("BOUNDED_SCALAR", UPWIND::BOUNDED_SCALAR)
                    MakePair("CONVECTIVE_TEMPLATE", UPWIND::CONVECTIVE_TEMPLATE) MakePair("L2ROE", UPWIND::L2ROE)
                        MakePair("LMROE", UPWIND::LMROE) MakePair("SLAU2", UPWIND::SLAU2) MakePair("FDS", UPWIND::FDS)
                            MakePair("LAX-FRIEDRICH", UPWIND::LAX_FRIEDRICH) MakePair("UDS", UPWIND::UDS)};

/*!
 * \brief Types of FEM spatial discretizations
 */
enum EnumFem {
  NO_FEM = 0, /*!< \brief No finite element scheme is used. */
  DG = 1      /*!< \brief Discontinuous Galerkin numerical method. */
};
static const MapType<std::string, EnumFem> FEM_MAP = {MakePair("NONE", NO_FEM) MakePair("DG", DG)};

/*!
 * \brief Types of shock capturing method in Discontinuous Galerkin numerical method.
 */
enum class FemShockCapturingDg {
  NONE,   /*!< \brief Shock capturing is not used. */
  PERSSON /*!< \brief Per-Olof Persson's sub-cell shock capturing method. */
};
static const MapType<std::string, FemShockCapturingDg> SHOCK_CAPTURING_DG_MAP = {
    MakePair("NONE", FemShockCapturingDg::NONE) MakePair("PERSSON", FemShockCapturingDg::PERSSON)};

/*!
 * \brief Types of matrix coloring to compute a sparse Jacobian matrix.
 */
enum EnumMatrixColoring {
  GREEDY_COLORING = 0, /*!< \brief Greedy type of algorithm for the coloring. */
  NATURAL_COLORING = 1 /*!< \brief One color for every DOF, very slow. Only to be used for debugging. */
};
static const MapType<std::string, EnumMatrixColoring> MATRIX_COLORING_MAP = {
    MakePair("GREEDY_COLORING", GREEDY_COLORING) MakePair("NATURAL_COLORING", NATURAL_COLORING)};

/*!
 * \brief Types of slope limiters
 */
enum class LIMITER {
  NONE,                 /*!< \brief No limiter. */
  VENKATAKRISHNAN,      /*!< \brief Slope limiter using Venkatakrisnan method (stencil formulation). */
  NISHIKAWA_R3,         /*!< \brief Slope limiter using Nishikawa's R3 method (stencil formulation). */
  NISHIKAWA_R4,         /*!< \brief Slope limiter using Nishikawa's R4 method (stencil formulation). */
  NISHIKAWA_R5,         /*!< \brief Slope limiter using Nishikawa's R5 method (stencil formulation). */
  VENKATAKRISHNAN_WANG, /*!< \brief Slope limiter using Venkatakrisnan method, eps based on solution (stencil
                           formulation). */
  BARTH_JESPERSEN,      /*!< \brief Slope limiter using Barth-Jespersen method (stencil formulation). */
  VAN_ALBADA_EDGE,      /*!< \brief Slope limiter using Van Albada method (edge formulation). */
  SHARP_EDGES,          /*!< \brief Slope limiter using sharp edges. */
  WALL_DISTANCE         /*!< \brief Slope limiter using wall distance. */
};
static const MapType<std::string, LIMITER> LIMITER_MAP = {
    MakePair("NONE", LIMITER::NONE) MakePair("VENKATAKRISHNAN", LIMITER::VENKATAKRISHNAN)
        MakePair("NISHIKAWA_R3", LIMITER::NISHIKAWA_R3) MakePair("NISHIKAWA_R4", LIMITER::NISHIKAWA_R4) MakePair(
            "NISHIKAWA_R5", LIMITER::NISHIKAWA_R5) MakePair("VENKATAKRISHNAN_WANG", LIMITER::VENKATAKRISHNAN_WANG)
            MakePair("BARTH_JESPERSEN", LIMITER::BARTH_JESPERSEN) MakePair("VAN_ALBADA_EDGE", LIMITER::VAN_ALBADA_EDGE)
                MakePair("SHARP_EDGES", LIMITER::SHARP_EDGES) MakePair("WALL_DISTANCE", LIMITER::WALL_DISTANCE)};

/*!
 * \brief Types of turbulent models
 */
enum class TurbModel {
  NONE, /*!< \brief No turbulence model. */
  SA,   /*!< \brief Kind of Turbulent model (Spalart-Allmaras). */
  SST,  /*!< \brief Kind of Turbulence model (Menter SST). */
};
static const MapType<std::string, TurbModel> TURB_MODEL_MAP = {
    MakePair("NONE", TurbModel::NONE) MakePair("SA", TurbModel::SA) MakePair("SST", TurbModel::SST)};

/*!
 * \brief Families of turbulence models
 */
enum class TurbFamily {
  NONE, /*!< \brief No turbulence model. */
  SA,   /*!< \brief Spalart-Allmaras variants. */
  KW,   /*!< \brief k-w models. */
};
/*!
 * \brief Associate turb models with their family
 */
inline TurbFamily TurbModelFamily(TurbModel model) {
  switch (model) {
    case TurbModel::NONE:
      return TurbFamily::NONE;
    case TurbModel::SA:
      return TurbFamily::SA;
    case TurbModel::SST:
      return TurbFamily::KW;
  }
  return TurbFamily::NONE;
}

/*!
 * \brief SST Options
 */
enum class SstOptions {
  NONE,        /*!< \brief No SST Turb model. */
  V1994,       /*!< \brief 1994 Menter k-w SST model. */
  V2003,       /*!< \brief 2003 Menter k-w SST model. */
  V1994M,      /*!< \brief 1994m Menter k-w SST model. */
  V2003M,      /*!< \brief 2003m Menter k-w SST model. */
  SUST,        /*!< \brief Menter k-w SST model with sustaining terms. */
  V,           /*!< \brief Menter k-w SST model with vorticity production terms. */
  KL,          /*!< \brief Menter k-w SST model with Kato-Launder production terms. */
  UQ,          /*!< \brief Menter k-w SST model with uncertainty quantification modifications. */
  COMP_WILCOX, /*!< \brief Menter k-w SST model with Compressibility correction of Wilcox. */
  COMP_SARKAR, /*!< \brief Menter k-w SST model with Compressibility correction of Sarkar. */
  DLL,         /*!< \brief Menter k-w SST model with dimensionless lower limit clipping of turbulence variables. */
};
static const MapType<std::string, SstOptions> SST_OPTIONS_MAP = {
    MakePair("NONE", SstOptions::NONE) MakePair("V1994m", SstOptions::V1994M) MakePair("V2003m", SstOptions::V2003M)
    /// TODO: For now we do not support "unmodified" versions of SST.
    // MakePair("V1994", SST_OPTIONS::V1994)
    // MakePair("V2003", SST_OPTIONS::V2003)
    MakePair("SUSTAINING", SstOptions::SUST) MakePair("VORTICITY", SstOptions::V)
        MakePair("KATO-LAUNDER", SstOptions::KL) MakePair("UQ", SstOptions::UQ)
            MakePair("COMPRESSIBILITY-WILCOX", SstOptions::COMP_WILCOX) MakePair(
                "COMPRESSIBILITY-SARKAR", SstOptions::COMP_SARKAR) MakePair("DIMENSIONLESS_LIMIT", SstOptions::DLL)};

/*!
 * \brief Structure containing parsed SST options.
 */
struct SSTParsedOptions {
  SstOptions version = SstOptions::V1994;   /*!< \brief Enum SST base model. */
  SstOptions production = SstOptions::NONE; /*!< \brief Enum for production corrections/modifiers for SST model. */
  bool sust = false;                        /*!< \brief Bool for SST model with sustaining terms. */
  bool uq = false;                          /*!< \brief Bool for using uncertainty quantification. */
  bool modified = false;                    /*!< \brief Bool for modified (m) SST model. */
  bool compWilcox = false;                  /*!< \brief Bool for compressibility correction of Wilcox. */
  bool compSarkar = false;                  /*!< \brief Bool for compressibility correction of Sarkar. */
  bool dll = false;                         /*!< \brief Bool dimensionless lower limit. */
};

/*!
 * \brief Function to parse SST options.
 * \param[in] SST_Options - Selected SST option from config.
 * \param[in] nSST_Options - Number of options selected.
 * \param[in] rank - MPI rank.
 * \return Struct with SST options.
 */
inline SSTParsedOptions ParseSSTOptions(const SstOptions* SST_Options, unsigned short nSST_Options, int rank) {
  SSTParsedOptions sstParsedOptions;

  auto isPresent = [&](SstOptions option) {
    const auto sstOptionsEnd = SST_Options + nSST_Options;
    return std::find(SST_Options, sstOptionsEnd, option) != sstOptionsEnd;
  };

  const bool found1994 = isPresent(SstOptions::V1994);
  const bool found2003 = isPresent(SstOptions::V2003);
  const bool found1994m = isPresent(SstOptions::V1994M);
  const bool found2003m = isPresent(SstOptions::V2003M);

  const bool defaultVersion = !found1994 && !found1994m && !found2003 && !found2003m;

  const bool sst1994 = found1994 || found1994m;
  /*--- Default version since v8. ---*/
  const bool sst2003 = found2003 || found2003m || defaultVersion;

  /*--- When V2003m or V1994m is selected, we automatically select sstM. ---*/
  const bool sstM = found1994m || found2003m || defaultVersion;

  const bool sstSust = isPresent(SstOptions::SUST);
  const bool sstV = isPresent(SstOptions::V);
  const bool sstKl = isPresent(SstOptions::KL);
  const bool sstUq = isPresent(SstOptions::UQ);
  const bool sstCompWilcox = isPresent(SstOptions::COMP_WILCOX);
  const bool sstCompSarkar = isPresent(SstOptions::COMP_SARKAR);
  const bool sstDll = isPresent(SstOptions::DLL);

  if (sst1994 && sst2003) {
    SU2_MPI::Error("Two versions (1994 and 2003) selected for SST_OPTIONS. Please choose only one.", CURRENT_FUNCTION);
  } else if (sst2003) {
    sstParsedOptions.version = SstOptions::V2003;
  } else {
    sstParsedOptions.version = SstOptions::V1994;
  }

  // Parse production modifications
  if ((int(sstV) + int(sstKl) + int(sstUq)) > 1) {
    SU2_MPI::Error("Please select only one SST production term modifier (VORTICITY, KATO-LAUNDER, or UQ).",
                   CURRENT_FUNCTION);
  } else if (sstV) {
    sstParsedOptions.production = SstOptions::V;
  } else if (sstKl) {
    sstParsedOptions.production = SstOptions::KL;
  } else if (sstUq) {
    sstParsedOptions.production = SstOptions::UQ;
  }

  // Parse compressibility options
  if (sstCompWilcox && sstCompSarkar) {
    SU2_MPI::Error(
        "Please select only one compressibility correction (COMPRESSIBILITY-WILCOX or COMPRESSIBILITY-SARKAR).",
        CURRENT_FUNCTION);
  } else if (sstCompWilcox) {
    sstParsedOptions.production = SstOptions::COMP_WILCOX;
  } else if (sstCompSarkar) {
    sstParsedOptions.production = SstOptions::COMP_SARKAR;
  }

  sstParsedOptions.sust = sstSust;
  sstParsedOptions.modified = sstM;
  sstParsedOptions.uq = sstUq;
  sstParsedOptions.compWilcox = sstCompWilcox;
  sstParsedOptions.compSarkar = sstCompSarkar;
  sstParsedOptions.dll = sstDll;

  return sstParsedOptions;
}

/*!
 * \brief Structure containing multigrid options.
 */
struct CMGOptions {
  su2double mgSmoothResThreshold{0.0};        /*!< \brief RMS reduction threshold for MG smoothing early exit. */
  su2double mgSmoothCoeff{0.0};               /*!< \brief Jacobi smoother coefficient for coarse-grid correction. */
  unsigned long mgMinMeshSize{0};             /*!< \brief Minimum CVs on coarsest MG level, over all ranks. */
  std::vector<unsigned short> mgPreSmooth;    /*!< \brief Multigrid pre-smoothing iterations per level. */
  std::vector<unsigned short> mgPostSmooth;   /*!< \brief Multigrid post-smoothing iterations per level. */
  std::vector<unsigned short> mgCorrecSmooth; /*!< \brief Multigrid Jacobi correction-smoothing per level. */
  std::vector<su2double> mgCflScaling; /*!< \brief Per-level CFL scaling factors relative to the previous (finer) level.
                                          Entry [i] scales level i+1 from level i. Size = nMGLevels. */
  bool mgSmoothEarlyExit{false};       /*!< \brief Enable early exit for MG smoothing iterations. */
  bool mgSmoothOutput{false};          /*!< \brief Output compact per-cycle smoothing summary. */
  su2double mgSmoothStagnationTol{
      0.0}; /*!< \brief Stagnation early exit: stop if current_rms >= prev_rms * tol. 0 = disabled. */
  bool mgImplicitLines{false};      /*!< \brief Enable implicit-lines agglomeration from walls. */
  unsigned long mgStartupIter{100}; /*!< \brief Iterations per mesh during FMG startup, and the length of each level's
                                       CFL ramp. 0 = no iteration budget. */
  su2double mgStartupConvergence{-2.0}; /*!< \brief FMG: orders of magnitude (log10) that CONV_FIELD must drop on the
                                                 active level before promoting to the next finer one. Negative is a
                                                 drop, as for CONV_RESIDUAL_MINVAL. */
  su2double mgStartupStagnation{0.99};  /*!< \brief FMG: promote when the residual ratio between successive iterations
                                           exceeds this. 0 = disabled. */
  unsigned long mgStartupStagnationIter{
      5}; /*!< \brief FMG: consecutive stalled iterations required before promoting. 0 = disabled. */
};

/*!
 * \brief SST rough-wall boundary conditions Options
 */
enum class RoughsstModel {
  WILCOX1998, /*!< \brief Wilcox 1998 boundary conditions for rough walls. */
  WILCOX2006, /*!< \brief Wilcox 2006 boundary conditions for rough walls / default version if roughness is applied. */
  LIMITER_KNOPP,  /*!< \brief Knopp eddy viscosity limiter. */
  LIMITER_AUPOIX, /*!< \brief Aupoix eddy viscosity limiter. */
};
static const MapType<std::string, RoughsstModel> ROUGH_SST_MODEL_MAP = {
    MakePair("WILCOX1998", RoughsstModel::WILCOX1998) MakePair("WILCOX2006", RoughsstModel::WILCOX2006) MakePair(
        "LIMITER_KNOPP", RoughsstModel::LIMITER_KNOPP) MakePair("LIMITER_AUPOIX", RoughsstModel::LIMITER_AUPOIX)};

/*!
 * \brief SA Options
 */
enum class SaOptions {
  NONE,    /*!< \brief No option / default. */
  NEG,     /*!< \brief Negative SA. */
  EDW,     /*!< \brief Edwards version. */
  FT2,     /*!< \brief Use FT2 term. */
  QCR2000, /*!< \brief Quadratic constitutive relation. */
  COMP,    /*!< \brief Compressibility correction. */
  ROT,     /*!< \brief Rotation correction. */
  BC,      /*!< \brief Bas-Cakmakcioclu transition. */
  EXP,     /*!< \brief Allow experimental combinations of options (according to TMR). */
};
static const MapType<std::string, SaOptions> SA_OPTIONS_MAP = {
    MakePair("NONE", SaOptions::NONE) MakePair("NEGATIVE", SaOptions::NEG) MakePair("EDWARDS", SaOptions::EDW) MakePair(
        "WITHFT2", SaOptions::FT2) MakePair("QCR2000", SaOptions::QCR2000) MakePair("COMPRESSIBILITY", SaOptions::COMP)
        MakePair("ROTATION", SaOptions::ROT) MakePair("BCM", SaOptions::BC) MakePair("EXPERIMENTAL", SaOptions::EXP)};

/*!
 * \brief Structure containing parsed SA options.
 */
struct SAParsedOptions {
  SaOptions version = SaOptions::NONE; /*!< \brief SA base model. */
  bool ft2 = false;                    /*!< \brief Use ft2 term. */
  bool qcr2000 = false;                /*!< \brief Use QCR-2000. */
  bool comp = false;                   /*!< \brief Use compressibility correction. */
  bool rot = false;                    /*!< \brief Use rotation correction. */
  bool bc = false;                     /*!< \brief BC transition. */
};

/*!
 * \brief Function to parse SA options.
 * \param[in] SA_Options - Selected SA option from config.
 * \param[in] nSA_Options - Number of options selected.
 * \param[in] rank - MPI rank.
 * \return Struct with SA options.
 */
inline SAParsedOptions ParseSAOptions(const SaOptions* SA_Options, unsigned short nSA_Options, int rank) {
  SAParsedOptions saParsedOptions;

  auto isPresent = [&](SaOptions option) {
    const auto saOptionsEnd = SA_Options + nSA_Options;
    return std::find(SA_Options, saOptionsEnd, option) != saOptionsEnd;
  };

  const bool foundNeg = isPresent(SaOptions::NEG);
  const bool foundEdw = isPresent(SaOptions::EDW);
  const bool foundBsl = !foundNeg && !foundEdw;

  if (foundNeg && foundEdw) {
    SU2_MPI::Error("Two versions (Negative and Edwards) selected for SA_OPTIONS. Please choose only one.",
                   CURRENT_FUNCTION);
  }

  if (foundBsl) {
    saParsedOptions.version = SaOptions::NONE;
  } else if (foundNeg) {
    saParsedOptions.version = SaOptions::NEG;
  } else {
    saParsedOptions.version = SaOptions::EDW;
  }
  saParsedOptions.ft2 = isPresent(SaOptions::FT2);
  saParsedOptions.qcr2000 = isPresent(SaOptions::QCR2000);
  saParsedOptions.comp = isPresent(SaOptions::COMP);
  saParsedOptions.rot = isPresent(SaOptions::ROT);
  saParsedOptions.bc = isPresent(SaOptions::BC);

  /*--- Validate user settings when not in experimental mode. ---*/
  if (!isPresent(SaOptions::EXP)) {
    const bool anyButBc = saParsedOptions.ft2 || saParsedOptions.qcr2000 || saParsedOptions.comp || saParsedOptions.rot;

    switch (saParsedOptions.version) {
      case SaOptions::NEG:
        if (!saParsedOptions.ft2 || saParsedOptions.bc)
          SU2_MPI::Error(
              "A non-standard version of SA-neg was requested (see https://turbmodels.larc.nasa.gov/spalart.html).\n"
              "If you want to continue, add EXPERIMENTAL to SA_OPTIONS.",
              CURRENT_FUNCTION);
        break;
      case SaOptions::EDW:
        if (anyButBc || saParsedOptions.bc)
          SU2_MPI::Error(
              "A non-standard version of SA-noft2-Edwards was requested (see "
              "https://turbmodels.larc.nasa.gov/spalart.html).\n"
              "If you want to continue, add EXPERIMENTAL to SA_OPTIONS.",
              CURRENT_FUNCTION);
        break;
      default:
        if (saParsedOptions.bc && anyButBc)
          SU2_MPI::Error(
              "A non-standard version of SA-BCM was requested (see https://turbmodels.larc.nasa.gov/spalart.html).\n"
              "If you want to continue, add EXPERIMENTAL to SA_OPTIONS.",
              CURRENT_FUNCTION);
        break;
    }
  }
  return saParsedOptions;
}

/*!
 * \brief Types of transition models
 */
enum class TurbTransModel {
  NONE, /*!< \brief No transition model. */
  LM,   /*!< \brief Kind of transition model (Langtry-Menter (LM) for SST and Spalart-Allmaras). */
};
static const MapType<std::string, TurbTransModel> TRANS_MODEL_MAP = {MakePair("NONE", TurbTransModel::NONE)
                                                                         MakePair("LM", TurbTransModel::LM)};

/*!
 * \brief LM Options
 */
enum class LmOptions {
  NONE,           /*!< \brief No option / default. */
  LM2015,         /*!< \brief Cross-flow corrections. */
  MALAN,          /*!< \brief Kind of transition correlation model (Malan). */
  SULUKSNA,       /*!< \brief Kind of transition correlation model (Suluksna). */
  KRAUSE,         /*!< \brief Kind of transition correlation model (Krause). */
  KRAUSE_HYPER,   /*!< \brief Kind of transition correlation model (Krause hypersonic). */
  MEDIDA_BAEDER,  /*!< \brief Kind of transition correlation model (Medida-Baeder). */
  MEDIDA,         /*!< \brief Kind of transition correlation model (Medida). */
  MENTER_LANGTRY, /*!< \brief Kind of transition correlation model (Menter-Langtry). */
  DEFAULT         /*!< \brief Kind of transition correlation model (Menter-Langtry if SST, MALAN if SA). */
};

static const MapType<std::string, LmOptions> LM_OPTIONS_MAP = {
    MakePair("NONE", LmOptions::NONE) MakePair("LM2015", LmOptions::LM2015) MakePair("MALAN", LmOptions::MALAN)
        MakePair("SULUKSNA", LmOptions::SULUKSNA) MakePair("KRAUSE", LmOptions::KRAUSE)
            MakePair("KRAUSE_HYPER", LmOptions::KRAUSE_HYPER) MakePair("MEDIDA_BAEDER", LmOptions::MEDIDA_BAEDER)
                MakePair("MENTER_LANGTRY", LmOptions::MENTER_LANGTRY) MakePair("DEFAULT", LmOptions::DEFAULT)};

/*!
 * \brief Types of transition correlations
 */
enum class TurbTransCorrelation {
  MALAN,          /*!< \brief Kind of transition correlation model (Malan). */
  SULUKSNA,       /*!< \brief Kind of transition correlation model (Suluksna). */
  KRAUSE,         /*!< \brief Kind of transition correlation model (Krause). */
  KRAUSE_HYPER,   /*!< \brief Kind of transition correlation model (Krause hypersonic). */
  MEDIDA_BAEDER,  /*!< \brief Kind of transition correlation model (Medida-Baeder). */
  MEDIDA,         /*!< \brief Kind of transition correlation model (Medida). */
  MENTER_LANGTRY, /*!< \brief Kind of transition correlation model (Menter-Langtry). */
  DEFAULT         /*!< \brief Kind of transition correlation model (Menter-Langtry if SST, MALAN if SA). */
};

/*!
 * \brief Structure containing parsed LM options.
 */
struct LMParsedOptions {
  LmOptions version = LmOptions::NONE; /*!< \brief LM base model. */
  bool lm2015 = false;                 /*!< \brief Use cross-flow corrections. */
  TurbTransCorrelation correlation = TurbTransCorrelation::DEFAULT;
};

/*!
 * \brief Function to parse LM options.
 * \param[in] LM_Options - Selected LM option from config.
 * \param[in] nLM_Options - Number of options selected.
 * \param[in] rank - MPI rank.
 * \return Struct with SA options.
 */
inline LMParsedOptions ParseLMOptions(const LmOptions* LM_Options, unsigned short nLM_Options, int rank,
                                      TurbModel kindTurbModel) {
  LMParsedOptions lmParsedOptions;

  auto isPresent = [&](LmOptions option) {
    const auto lmOptionsEnd = LM_Options + nLM_Options;
    return std::find(LM_Options, lmOptionsEnd, option) != lmOptionsEnd;
  };

  lmParsedOptions.lm2015 = isPresent(LmOptions::LM2015);

  int nFoundCorrelations = 0;
  if (isPresent(LmOptions::MALAN)) {
    lmParsedOptions.correlation = TurbTransCorrelation::MALAN;
    nFoundCorrelations++;
  }
  if (isPresent(LmOptions::SULUKSNA)) {
    lmParsedOptions.correlation = TurbTransCorrelation::SULUKSNA;
    nFoundCorrelations++;
  }
  if (isPresent(LmOptions::KRAUSE)) {
    lmParsedOptions.correlation = TurbTransCorrelation::KRAUSE;
    nFoundCorrelations++;
  }
  if (isPresent(LmOptions::KRAUSE_HYPER)) {
    lmParsedOptions.correlation = TurbTransCorrelation::KRAUSE_HYPER;
    nFoundCorrelations++;
  }
  if (isPresent(LmOptions::MEDIDA_BAEDER)) {
    lmParsedOptions.correlation = TurbTransCorrelation::MEDIDA_BAEDER;
    nFoundCorrelations++;
  }
  if (isPresent(LmOptions::MEDIDA)) {
    lmParsedOptions.correlation = TurbTransCorrelation::MEDIDA;
    nFoundCorrelations++;
  }
  if (isPresent(LmOptions::MENTER_LANGTRY)) {
    lmParsedOptions.correlation = TurbTransCorrelation::MENTER_LANGTRY;
    nFoundCorrelations++;
  }

  if (nFoundCorrelations > 1) {
    SU2_MPI::Error("Two correlations selected for LM_OPTIONS. Please choose only one.", CURRENT_FUNCTION);
  }

  if (lmParsedOptions.correlation == TurbTransCorrelation::DEFAULT) {
    if (kindTurbModel == TurbModel::SST) {
      lmParsedOptions.correlation = TurbTransCorrelation::MENTER_LANGTRY;
    } else if (kindTurbModel == TurbModel::SA) {
      lmParsedOptions.correlation = TurbTransCorrelation::MALAN;
    }
  }

  return lmParsedOptions;
}

/*!
 * \brief Structure containing parsed options for data-driven fluid model.
 */
struct DataDrivenFluidParsedOptions {
  su2double newtonRelaxation = 1.0; /*!< \brief Relaxation factor for Newton solvers in data-driven fluid models. */
  bool usePINN = false;             /*!< \brief Use physics-informed method for data-driven fluid modeling. */
  EnumDatadrivenMethod interpAlgorithmType =
      EnumDatadrivenMethod::MLP;    /*!< \brief Interpolation algorithm used for data-driven fluid model. */
  unsigned short nFilenames = 1;    /*!< \brief Number of datasets. */
  std::string* datadrivenFilenames; /*!< \brief Dataset information for data-driven fluid models. */
};

/*!
 * \brief types of species transport models
 */
enum class SpeciesModel {
  NONE,              /*!< \brief No scalar transport model. */
  SPECIES_TRANSPORT, /*!< \brief species transport model. */
  FLAMELET,          /*!< \brief flamelet model. */
};
static const MapType<std::string, SpeciesModel> SPECIES_MODEL_MAP = {MakePair("NONE", SpeciesModel::NONE) MakePair(
    "SPECIES_TRANSPORT", SpeciesModel::SPECIES_TRANSPORT) MakePair("FLAMELET", SpeciesModel::FLAMELET)};

/*!
 * \brief Progress variable and enthalpy are the first and second entries in the lookup table.
 * \note The order matters.
 */
enum FlameletScalarVariables {
  I_PROGVAR,
  I_ENTH,
  I_MIXFRAC,
};

/*!
 * \brief the source terms for the flamelet method. At the moment only progress variable
 */
enum FlameletScalarSources { I_SRC_TOT_PROGVAR };

/*!
 * \brief Look-up operations for the flamelet scalar solver.
 */
enum FlameletLookupOps {
  THERMO,  /*!< \brief Thermochemical properties (temperature, density, diffusivity, etc.). */
  PREFDIF, /*!< \brief Preferential diffusion scalars. */
  SOURCES, /*!< \brief Scalar source terms (controlling variables, passive species).*/
  LOOKUP,  /*!< \brief Passive look-up variables specified in config. */
};

/*!
 * \brief The preferential diffusion scalar indices for the preferential diffusion model.
 */
enum FlameletPrefDiffScalars {
  I_BETA_PROGVAR,      /*!< \brief Preferential diffusion scalar for the progress variable. */
  I_BETA_ENTH_THERMAL, /*!< \brief Preferential diffusion scalar for temperature. */
  I_BETA_ENTH,         /*!< \brief Preferential diffusion scalar for total enthalpy. */
  I_BETA_MIXFRAC,      /*!< \brief Preferential diffusion scalar for mixture fraction. */
  N_BETA_TERMS,        /*!< \brief Total number of preferential diffusion scalars. */
};

/*!
 * \brief Flame initialization options for the flamelet solver.
 */
enum class FlameletInitType {
  FLAME_FRONT, /*!< \brief Straight flame front. */
  SPARK,       /*!< \brief Species reaction rate in a set location. */
  NONE,        /*!< \brief No ignition, cold flow only. */
};

static const MapType<std::string, FlameletInitType> FLAMELET_INIT_MAP = {
    MakePair("NONE", FlameletInitType::NONE) MakePair("FLAME_FRONT", FlameletInitType::FLAME_FRONT)
        MakePair("SPARK", FlameletInitType::SPARK)};

/*!
 * \brief Selects the source of wall/inlet enthalpy boundary conditions for the flamelet solver.
 * SPECIES_MARKERS (default): inlet H is taken directly from MARKER_INLET_SPECIES; wall enthalpy BC
 * is obtained from MARKER_WALL_SPECIES.
 * FLOW_MARKERS: inlet H is derived from the MARKER_INLET temperature via a Newton iteration on the
 * LUT (reverse lookup using Z,T) from MARKER_ISOTHERMAL or MARKER_HEATFLUX.
 */
enum class FlameletEnthalpyBc {
  FLOW_MARKERS,    /*!< \brief Derive inlet H from MARKER_INLET T (LUT Newton); walls from
                      MARKER_ISOTHERMAL/MARKER_HEATFLUX. */
  SPECIES_MARKERS, /*!< \brief Take inlet H directly from MARKER_INLET_SPECIES; walls from MARKER_WALL_SPECIES
                      (default). */
};

static const MapType<std::string, FlameletEnthalpyBc> FLAMELET_ENTHALPY_BC_MAP = {MakePair(
    "FLOW_MARKERS", FlameletEnthalpyBc::FLOW_MARKERS) MakePair("SPECIES_MARKERS", FlameletEnthalpyBc::SPECIES_MARKERS)};

/*!
 * \brief Structure containing parsed options for flamelet fluid model.
 */
struct FluidFlameletParsedOptions {
  /// TODO: Add python wrapper initialization option
  FlameletInitType ignitionMethod =
      FlameletInitType::NONE; /*!< \brief Method for solution ignition for flamelet problems. */
  FlameletEnthalpyBc enthalpyBc =
      FlameletEnthalpyBc::SPECIES_MARKERS; /*!< \brief Source of enthalpy BCs: species markers (default,
                                              backward-compatible) or flow markers. */
  unsigned short nScalars = 0;             /*!< \brief Number of transported scalars for flamelet LUT approach. */
  unsigned short nLookups = 0;             /*!< \brief Number of lookup variables, for visualization only. */
  unsigned short nTableSources = 0;        /*!< \brief Number of transported scalar source terms for LUT. */
  unsigned short nUserScalars = 0;         /*!< \brief Number of user defined (auxiliary) scalar transport equations. */
  unsigned short nUserSources =
      0; /*!< \brief Number of source terms for user defined (auxiliary) scalar transport equations. */
  unsigned short nControlVars = 0; /*!< \brief Number of controlling variables (independent variables) for the LUT. */

  std::string* controllingVariableNames; /*!< \brief Names of the independent, transported scalars. */
  std::string* cvSourceNames;   /*!< \brief Names of the source terms of the independent, transported scalars. */
  std::string* lookupNames;     /*!< \brief Names of the passive look-up terms. */
  std::string* userScalarNames; /*!< \brief Names of the passive transported scalars. */
  std::string* userSourceNames; /*!< \brief Names of the source terms of the passive transported scalars. */

  std::array<su2double, 8> flameInit{{0, 0, 0,            /* flame offset (x,y,z) */
                                      1, 0, 0,            /* flame normal (nx, ny, nz) */
                                      5e-3, 1}};          /*!< \brief Flame front initialization parameters. */
  std::array<su2double, 6> sparkInit{{0, 0, 0, 0, 0, 0}}; /*!< \brief Spark ignition initialization parameters. */
  su2double* sparkReactionRates;       /*!< \brief Source terms for flamelet spark ignition option. */
  unsigned short nspark;               /*!< \brief Number of source terms for spark initialization. */
  bool preferentialDiffusion = false;  /*!< \brief Preferential diffusion physics for flamelet solver.*/
  bool thickenedflameCorrection{true}; /*!< \brief Thickened flame correction. */
  su2double flameTIgnition = 5000;     /*!< \brief Ignition temperature for the flame, used for initialization. */

  /*!
   * \brief Whether the artificial spark is active at the given iteration.
   * \param[in] iter - Iteration counter that times the spark, see CConfig::GetIgnitionIter().
   */
  bool SparkActive(unsigned long iter) const {
    if (ignitionMethod != FlameletInitType::SPARK) return false;
    const unsigned long start = static_cast<unsigned long>(std::ceil(SU2_TYPE::GetValue(sparkInit[4])));
    const unsigned long duration = static_cast<unsigned long>(std::ceil(SU2_TYPE::GetValue(sparkInit[5])));
    return (iter >= start) && (iter <= start + duration);
  }

  /*!
   * \brief Whether a point is inside the spark region.
   * \param[in] nDim - Number of dimensions.
   * \param[in] coord - Coordinates of the point.
   */
  bool InSpark(unsigned short nDim, const su2double* coord) const {
    su2double dist2 = 0.0;
    for (unsigned short iDim = 0; iDim < nDim; iDim++)
      dist2 += (coord[iDim] - sparkInit[iDim]) * (coord[iDim] - sparkInit[iDim]);
    return dist2 < sparkInit[3] * sparkInit[3];
  }
};

/*!
 * \brief Structure containing the parsed options of the Cantera detailed chemistry model (FLUID_CANTERA).
 */
struct CanteraOptions {
  std::string mechanismFile;                       /*!< \brief Chemical reaction mechanism file, required. */
  std::string phaseName;                           /*!< \brief Name of the phase in the mechanism file, required. */
  std::string transportModel = "mixture-averaged"; /*!< \brief Cantera transport model. */
  unsigned short nSpeciesNames = 0;                /*!< \brief Number of species names. */
  std::string* speciesNames = nullptr;             /*!< \brief Names of the species, the last one is the remainder. */
  bool combustion = false;             /*!< \brief Add the chemical source terms to the species equations. */
  su2double sparkTemperature = 1000.0; /*!< \brief Temperature inside the spark region while it is active. */
  bool sourceJacobian = true;          /*!< \brief Diagonal chemical sink Jacobian in the implicit species equations. */
  su2double minTemperature = 500.0;    /*!< \brief Temperature below which the chemistry is skipped. */
  bool correctionVelocity = true;      /*!< \brief Correction velocity of the species diffusion fluxes. */
};

/*!
 * \brief Types of subgrid scale models
 */
enum class TurbSgsModel {
  NONE,         /*!< \brief No subgrid scale model. */
  IMPLICIT_LES, /*!< \brief Implicit LES, i.e. no explicit SGS model. */
  SMAGORINSKY,  /*!< \brief Smagorinsky SGS model. */
  WALE,         /*!< \brief Wall-Adapting Local Eddy-viscosity SGS model. */
  VREMAN        /*!< \brief Vreman SGS model. */
};
static const MapType<std::string, TurbSgsModel> SGS_MODEL_MAP = {
    MakePair("NONE", TurbSgsModel::NONE) MakePair("IMPLICIT_LES", TurbSgsModel::IMPLICIT_LES)
        MakePair("SMAGORINSKY", TurbSgsModel::SMAGORINSKY) MakePair("WALE", TurbSgsModel::WALE)
            MakePair("VREMAN", TurbSgsModel::VREMAN)};

/*!
 * \brief Types of window (weight) functions for cost functional
 */
enum class WindowFunction {
  SQUARE,      /*!< \brief No weight function  (order 1)*/
  HANN,        /*!< \brief Hann-type weight function (order 3) */
  HANN_SQUARE, /*!< \brief Hann-squared type weight function (order 5)*/
  BUMP,        /*!< \brief bump type weight function (exponential order of convergence) */
};
static const MapType<std::string, WindowFunction> WINDOW_MAP = {
    MakePair("SQUARE", WindowFunction::SQUARE) MakePair("HANN", WindowFunction::HANN)
        MakePair("HANN_SQUARE", WindowFunction::HANN_SQUARE) MakePair("BUMP", WindowFunction::BUMP)};

/*!
 * \brief Types of hybrid RANS/LES models
 */
enum EnumHybridransles {
  NO_HYBRIDRANSLES = 0, /*!< \brief No turbulence model. */
  SA_DES = 1,           /*!< \brief Kind of Hybrid RANS/LES (SA - Detached Eddy Simulation (DES)). */
  SA_DDES = 2,          /*!< \brief Kind of Hybrid RANS/LES (SA - Delayed DES (DDES) with Delta_max SGS ). */
  SA_ZDES = 3, /*!< \brief Kind of Hybrid RANS/LES (SA - Delayed DES (DDES) with Vorticity based SGS like Zonal DES). */
  SA_EDDES =
      4 /*!< \brief Kind of Hybrid RANS/LES (SA - Delayed DES (DDES) with Shear Layer Adapted SGS: Enhanced DDES). */
};
static const MapType<std::string, EnumHybridransles> HYBRID_RANSLES_MAP = {MakePair("NONE", NO_HYBRIDRANSLES) MakePair(
    "SA_DES", SA_DES) MakePair("SA_DDES", SA_DDES) MakePair("SA_ZDES", SA_ZDES) MakePair("SA_EDDES", SA_EDDES)};

/*!
 * \brief Types of Roe Low Dissipation Schemes
 */
enum EnumRoelowdiss {
  NO_ROELOWDISS = 0, /*!< \brief No Roe Low Dissipation model. */
  FD = 1,            /*!< \brief Numerical Blending based on DDES's F_d function */
  NTS = 2,           /*!< \brief Numerical Blending of Travin and Shur. */
  NTS_DUCROS = 3,    /*!< \brief Numerical Blending of Travin and Shur + Ducros' Shock Sensor. */
  FD_DUCROS = 4      /*!< \brief Numerical Blending based on DDES's F_d function + Ducros' Shock Sensor */
};
static const MapType<std::string, EnumRoelowdiss> ROE_LOW_DISS_MAP = {MakePair("NONE", NO_ROELOWDISS) MakePair(
    "FD", FD) MakePair("NTS", NTS) MakePair("NTS_DUCROS", NTS_DUCROS) MakePair("FD_DUCROS", FD_DUCROS)};

/*!
 * \brief Types of wall functions.
 */
enum class WallFunctions {
  NONE,                 /*!< \brief No wall function treatment, integration to the wall. Default behavior. */
  STANDARD_FUNCTION,    /*!< \brief Standard wall function. */
  ADAPTIVE_FUNCTION,    /*!< \brief Adaptive wall function. Formulation depends on y+. */
  SCALABLE_FUNCTION,    /*!< \brief Scalable wall function. */
  EQUILIBRIUM_MODEL,    /*!< \brief Equilibrium wall model for LES. */
  NONEQUILIBRIUM_MODEL, /*!< \brief Non-equilibrium wall model for LES. */
  LOGARITHMIC_MODEL     /*!< \brief Logarithmic law-of-the-wall model for LES. */
};
static const MapType<std::string, WallFunctions> WALL_FUNCTIONS_MAP = {
    MakePair("NO_WALL_FUNCTION", WallFunctions::NONE)
        MakePair("STANDARD_WALL_FUNCTION", WallFunctions::STANDARD_FUNCTION)
            MakePair("ADAPTIVE_WALL_FUNCTION", WallFunctions::ADAPTIVE_FUNCTION)
                MakePair("SCALABLE_WALL_FUNCTION", WallFunctions::SCALABLE_FUNCTION)
                    MakePair("EQUILIBRIUM_WALL_MODEL", WallFunctions::EQUILIBRIUM_MODEL)
                        MakePair("NONEQUILIBRIUM_WALL_MODEL", WallFunctions::NONEQUILIBRIUM_MODEL)
                            MakePair("LOGARITHMIC_WALL_MODEL", WallFunctions::LOGARITHMIC_MODEL)};

/*!
 * \brief Type of time integration schemes
 */
enum EnumTimeInt {
  RUNGE_KUTTA_EXPLICIT = 1,   /*!< \brief Explicit Runge-Kutta time integration definition. */
  EULER_EXPLICIT = 2,         /*!< \brief Explicit Euler time integration definition. */
  EULER_IMPLICIT = 3,         /*!< \brief Implicit Euler time integration definition. */
  CLASSICAL_RK4_EXPLICIT = 4, /*!< \brief Classical RK4 time integration definition. */
  ADER_DG = 5                 /*!< \brief ADER-DG time integration definition. */
};
static const MapType<std::string, EnumTimeInt> TIME_INT_MAP = {
    MakePair("RUNGE-KUTTA_EXPLICIT", RUNGE_KUTTA_EXPLICIT) MakePair("EULER_EXPLICIT", EULER_EXPLICIT)
        MakePair("EULER_IMPLICIT", EULER_IMPLICIT) MakePair("CLASSICAL_RK4_EXPLICIT", CLASSICAL_RK4_EXPLICIT)
            MakePair("ADER_DG", ADER_DG)};

/*!
 * \brief Type of predictor for the ADER-DG time integration scheme.
 */
enum EnumAderPredictor {
  ADER_ALIASED_PREDICTOR = 1,    /*!< \brief Aliased predictor, easiest to do. */
  ADER_NON_ALIASED_PREDICTOR = 2 /*!< \brief Non-aliased predictor. Consistent, but more difficult. */
};
static const MapType<std::string, EnumAderPredictor> ADER_PREDICTOR_MAP = {
    MakePair("ADER_ALIASED_PREDICTOR", ADER_ALIASED_PREDICTOR)
        MakePair("ADER_NON_ALIASED_PREDICTOR", ADER_NON_ALIASED_PREDICTOR)};

/*!
 * \brief Type of heat timestep calculation
 */
enum EnumHeatTimestep {
  MINIMUM = 1,    /*!< \brief Local time stepping based on minimum lambda.*/
  CONVECTIVE = 2, /*!< \brief Local time stepping based on convective spectral radius.*/
  VISCOUS = 3,    /*!< \brief Local time stepping based on viscous spectral radius.*/
  BYFLOW = 4,     /*!< \brief Unsing the mean solvers time step. */
};
static const MapType<std::string, EnumHeatTimestep> HEAT_TIME_STEP_MAP = {MakePair("LOCAL", MINIMUM) MakePair(
    "CONVECTIVE", CONVECTIVE) MakePair("VISCOUS", VISCOUS) MakePair("BYFLOW", BYFLOW)};

/*!
 * \brief Type of time integration schemes
 */
enum class StructTimeInt {
  NEWMARK_IMPLICIT,  /*!< \brief Implicit Newmark integration definition. */
  GENERALIZED_ALPHA, /*!< \brief Support for implementing another implicit method. */
};
static const MapType<std::string, StructTimeInt> TIME_INT_MAP_FEA = {
    MakePair("NEWMARK_IMPLICIT", StructTimeInt::NEWMARK_IMPLICIT)
    // MakePair("GENERALIZED_ALPHA", STRUCT_TIME_INT::GENERALIZED_ALPHA) Not fully implemented.
};

/*!
 * \brief Type of time integration schemes
 */
enum class StructSpaceIte {
  NEWTON,     /*!< \brief Full Newton-Rapshon method. */
  MOD_NEWTON, /*!< \brief Modified Newton-Raphson method. */
};
static const MapType<std::string, StructSpaceIte> SPACE_ITE_MAP_FEA = {
    MakePair("NEWTON_RAPHSON", StructSpaceIte::NEWTON) MakePair("MODIFIED_NEWTON_RAPHSON", StructSpaceIte::MOD_NEWTON)};

/*!
 * \brief Types of schemes to compute the flow gradient
 */
enum EnumFlowGradient {
  NO_GRADIENT = 0, /*!< \brief No gradient method. Only possible for reconstruction gradient, in which case, the option
                      chosen for NUM_METHOD_GRAD is used. */
  GREEN_GAUSS = 1, /*!< \brief Gradient computation using Green-Gauss theorem. */
  LEAST_SQUARES = 2,         /*!< \brief Gradient computation using unweighted least squares. */
  WEIGHTED_LEAST_SQUARES = 3 /*!< \brief Gradients computation using inverse-distance weighted least squares. */
};
static const MapType<std::string, EnumFlowGradient> GRADIENT_MAP = {
    MakePair("NONE", NO_GRADIENT) MakePair("GREEN_GAUSS", GREEN_GAUSS) MakePair("LEAST_SQUARES", LEAST_SQUARES)
        MakePair("WEIGHTED_LEAST_SQUARES", WEIGHTED_LEAST_SQUARES)};

/*!
 * \brief Types of action to take on a geometry structure
 */
enum GeometryAction {
  ALLOCATE = 0, /*!< \brief Allocate geometry structure. */
  UPDATE = 1    /*!< \brief Update geometry structure (grid moving, adaptation, etc.). */
};

/*!
 * \brief Types of action to perform when doing the geometry evaluation
 */
enum GeometryMode {
  FUNCTION = 0, /*!< \brief Geometrical analysis. */
  GRADIENT = 1  /*!< \brief Geometrical analysis and gradient using finite differences. */
};
static const MapType<std::string, GeometryMode> GEOMETRY_MODE_MAP = {MakePair("FUNCTION", FUNCTION)
                                                                         MakePair("GRADIENT", GRADIENT)};

/*!
 * \brief Types of boundary conditions
 */
enum BcType {
  EULER_WALL = 1,              /*!< \brief Boundary Euler wall definition. */
  FAR_FIELD = 2,               /*!< \brief Boundary far-field definition. */
  SYMMETRY_PLANE = 3,          /*!< \brief Boundary symmetry plane definition. */
  INLET_FLOW = 4,              /*!< \brief Boundary inlet flow definition. */
  OUTLET_FLOW = 5,             /*!< \brief Boundary outlet flow definition. */
  PERIODIC_BOUNDARY = 6,       /*!< \brief Periodic boundary definition. */
  NEARFIELD_BOUNDARY = 7,      /*!< \brief Near-Field boundary definition. */
  CUSTOM_BOUNDARY = 10,        /*!< \brief custom boundary definition. */
  DISPLACEMENT_BOUNDARY = 14,  /*!< \brief Boundary displacement definition. */
  LOAD_BOUNDARY = 15,          /*!< \brief Boundary Load definition. */
  FLOWLOAD_BOUNDARY = 16,      /*!< \brief Boundary Load definition. */
  SUPERSONIC_INLET = 19,       /*!< \brief Boundary supersonic inlet definition. */
  SUPERSONIC_OUTLET = 20,      /*!< \brief Boundary supersonic inlet definition. */
  ENGINE_INFLOW = 21,          /*!< \brief Boundary nacelle inflow. */
  ENGINE_EXHAUST = 22,         /*!< \brief Boundary nacelle exhaust. */
  RIEMANN_BOUNDARY = 24,       /*!< \brief Riemann Boundary definition. */
  ISOTHERMAL = 25,             /*!< \brief No slip isothermal wall boundary condition. */
  HEAT_FLUX = 26,              /*!< \brief No slip constant heat flux wall boundary condition. */
  HEAT_TRANSFER = 27,          /*!< \brief No slip heat transfer boundary condition. */
  ACTDISK_INLET = 32,          /*!< \brief Actuator disk inlet boundary definition. */
  ACTDISK_OUTLET = 33,         /*!< \brief Actuator disk outlet boundary definition. */
  CLAMPED_BOUNDARY = 34,       /*!< \brief Clamped Boundary definition. */
  LOAD_DIR_BOUNDARY = 35,      /*!< \brief Boundary Load definition. */
  LOAD_SINE_BOUNDARY = 36,     /*!< \brief Sine-waveBoundary Load definition. */
  GILES_BOUNDARY = 37,         /*!< \brief Giles Boundary definition. */
  INTERNAL_BOUNDARY = 38,      /*!< \brief Internal Boundary definition. */
  FLUID_INTERFACE = 39,        /*!< \brief Domain interface definition. */
  DISP_DIR_BOUNDARY = 40,      /*!< \brief Boundary displacement definition. */
  DAMPER_BOUNDARY = 41,        /*!< \brief Damper. */
  MIXING_PLANE_INTERFACE = 42, /*<  \breif Mxing plane */
  CHT_WALL_INTERFACE = 50,     /*!< \brief Domain interface definition. */
  SMOLUCHOWSKI_MAXWELL = 55,   /*!< \brief Smoluchoski/Maxwell wall boundary condition. */
  SEND_RECEIVE = 99,           /*!< \brief Boundary send-receive definition. */
};

/*!
 * \brief 2D Formulation for structural problems
 */
enum class Struct2dform {
  PLANE_STRESS, /*!< \brief Definition of plane stress solver. */
  PLANE_STRAIN  /*!< \brief Definition of plane strain solver. */
};
static const MapType<std::string, Struct2dform> ELAS_FORM_2D = {
    MakePair("PLANE_STRESS", Struct2dform::PLANE_STRESS) MakePair("PLANE_STRAIN", Struct2dform::PLANE_STRAIN)};

/*!
 * \brief Kinds of relaxation for multizone problems
 */
enum class BgsRelaxation {
  NONE,   /*!< \brief No relaxation in the strongly coupled approach. */
  FIXED,  /*!< \brief Relaxation with a fixed parameter. */
  AITKEN, /*!< \brief Relaxation using Aitken's dynamic parameter. */
};
static const MapType<std::string, BgsRelaxation> AITKEN_FORM_MAP = {MakePair("NONE", BgsRelaxation::NONE) MakePair(
    "FIXED_PARAMETER", BgsRelaxation::FIXED) MakePair("AITKEN_DYNAMIC", BgsRelaxation::AITKEN)};

/*!
 * \brief Types of dynamic transfer methods
 */
enum EnumDynTransferMethod {
  INSTANTANEOUS = 1, /*!< \brief No ramp, load is transfer instantaneously. */
  POL_ORDER_1 = 2,   /*!< \brief The load is transferred using a ramp. */
  POL_ORDER_3 = 3,   /*!< \brief The load is transferred using an order 3 polynomial function */
  POL_ORDER_5 = 4,   /*!< \brief The load is transferred using an order 5 polynomial function */
  SIGMOID_10 = 5,    /*!< \brief The load is transferred using a sigmoid with parameter 10 */
  SIGMOID_20 = 6     /*!< \brief The load is transferred using a sigmoid with parameter 20 */
};
static const MapType<std::string, EnumDynTransferMethod> DYN_TRANSFER_METHOD_MAP = {
    MakePair("INSTANTANEOUS", INSTANTANEOUS) MakePair("RAMP", POL_ORDER_1) MakePair("CUBIC", POL_ORDER_3)
        MakePair("QUINTIC", POL_ORDER_5) MakePair("SIGMOID_10", SIGMOID_10) MakePair("SIGMOID_20", SIGMOID_20)};

/*!
 * \brief Kinds of Design Variables for FEA problems
 */
enum EnumDvfea {
  NODV_FEA = 0,      /*!< \brief No design variable for FEA problems. */
  YOUNG_MODULUS = 1, /*!< \brief Young modulus (E) as design variable. */
  POISSON_RATIO = 2, /*!< \brief Poisson ratio (Nu) as design variable. */
  DENSITY_VAL = 3,   /*!< \brief Density (Rho) as design variable. */
  DEAD_WEIGHT = 4,   /*!< \brief Dead Weight (Rho_DL) as design variable. */
  ELECTRIC_FIELD = 5 /*!< \brief Electric field (E) as design variable. */
};
static const MapType<std::string, EnumDvfea> DVFEA_MAP = {
    MakePair("NONE", NODV_FEA) MakePair("YOUNG_MODULUS", YOUNG_MODULUS) MakePair("POISSON_RATIO", POISSON_RATIO)
        MakePair("DENSITY", DENSITY_VAL) MakePair("DEAD_WEIGHT", DEAD_WEIGHT)
            MakePair("ELECTRIC_FIELD", ELECTRIC_FIELD)};

/*!
 * \brief Kinds of radiation models
 */
enum class RadiationModel {
  NONE, /*!< \brief No radiation model */
  P1,   /*!< \brief P1 Radiation model. */
};
static const MapType<std::string, RadiationModel> RADIATION_MAP = {MakePair("NONE", RadiationModel::NONE)
                                                                       MakePair("P1", RadiationModel::P1)};

/*!
 * \brief Kinds of P1 initialization
 */
enum class P1Init {
  ZERO,        /*!< \brief Initialize the P1 model from zero values */
  TEMPERATURE, /*!< \brief Initialize the P1 model from blackbody energy computed from the initial temperature. */
};
static const MapType<std::string, P1Init> P1_INIT_MAP = {MakePair("ZERO", P1Init::ZERO)
                                                             MakePair("TEMPERATURE_INIT", P1Init::TEMPERATURE)};

/*!
 * \brief Kinds of coupling methods at CHT interfaces.
 * The first (temperature) part determines the BC method on the fluid side, the second (heatflux) part determines
 * the BC method on the solid side of the CHT interface.
 */
enum ChtCoupling {
  DIRECT_TEMPERATURE_NEUMANN_HEATFLUX,
  AVERAGED_TEMPERATURE_NEUMANN_HEATFLUX,
  DIRECT_TEMPERATURE_ROBIN_HEATFLUX,
  AVERAGED_TEMPERATURE_ROBIN_HEATFLUX,
};
static const MapType<std::string, ChtCoupling> CHT_COUPLING_MAP = {
    MakePair("DIRECT_TEMPERATURE_NEUMANN_HEATFLUX", ChtCoupling::DIRECT_TEMPERATURE_NEUMANN_HEATFLUX)
        MakePair("AVERAGED_TEMPERATURE_NEUMANN_HEATFLUX", ChtCoupling::AVERAGED_TEMPERATURE_NEUMANN_HEATFLUX)
            MakePair("DIRECT_TEMPERATURE_ROBIN_HEATFLUX", ChtCoupling::DIRECT_TEMPERATURE_ROBIN_HEATFLUX)
                MakePair("AVERAGED_TEMPERATURE_ROBIN_HEATFLUX", ChtCoupling::AVERAGED_TEMPERATURE_ROBIN_HEATFLUX)};

/*!
 * \brief Types Riemann boundary treatments
 */
enum RiemannType {
  TOTAL_CONDITIONS_PT = 1,     /*!< \brief User specifies total pressure, total temperature, and flow direction. */
  DENSITY_VELOCITY = 2,        /*!< \brief User specifies density and velocity, and flow direction. */
  STATIC_PRESSURE = 3,         /*!< \brief User specifies static pressure. */
  TOTAL_SUPERSONIC_INFLOW = 4, /*!< \brief User specifies total pressure, total temperature and Velocity components. */
  STATIC_SUPERSONIC_INFLOW_PT =
      5, /*!< \brief User specifies static pressure, static temperature, and Mach components. */
  STATIC_SUPERSONIC_INFLOW_PD =
      6,          /*!< \brief User specifies static pressure, static temperature, and Mach components. */
  MIXING_IN = 7,  /*!< \brief User does not specify anything; information is retrieved from the other domain */
  MIXING_OUT = 8, /*!< \brief User does not specify anything; information is retrieved from the other domain */
  SUPERSONIC_OUTFLOW = 9,
  RADIAL_EQUILIBRIUM = 10,
  TOTAL_CONDITIONS_PT_1D = 11,
  STATIC_PRESSURE_1D = 12,
  MIXING_IN_1D = 13,
  MIXING_OUT_1D = 14,
  MASS_FLOW_OUTLET = 15
};
static const MapType<std::string, RiemannType> RIEMANN_MAP = {
    MakePair("TOTAL_CONDITIONS_PT", TOTAL_CONDITIONS_PT) MakePair("DENSITY_VELOCITY", DENSITY_VELOCITY)
        MakePair("STATIC_PRESSURE", STATIC_PRESSURE) MakePair("TOTAL_SUPERSONIC_INFLOW", TOTAL_SUPERSONIC_INFLOW)
            MakePair("STATIC_SUPERSONIC_INFLOW_PT", STATIC_SUPERSONIC_INFLOW_PT)
                MakePair("STATIC_SUPERSONIC_INFLOW_PD", STATIC_SUPERSONIC_INFLOW_PD) MakePair("MIXING_IN", MIXING_IN)
                    MakePair("MIXING_OUT", MIXING_OUT) MakePair("MIXING_IN_1D", MIXING_IN_1D)
                        MakePair("MIXING_OUT_1D", MIXING_OUT_1D) MakePair("SUPERSONIC_OUTFLOW", SUPERSONIC_OUTFLOW)
                            MakePair("RADIAL_EQUILIBRIUM", RADIAL_EQUILIBRIUM)
                                MakePair("TOTAL_CONDITIONS_PT_1D", TOTAL_CONDITIONS_PT_1D)
                                    MakePair("STATIC_PRESSURE_1D", STATIC_PRESSURE_1D)
                                        MakePair("MASS_FLOW_OUTLET", MASS_FLOW_OUTLET)};

static const MapType<std::string, RiemannType> GILES_MAP = {
    MakePair("TOTAL_CONDITIONS_PT", TOTAL_CONDITIONS_PT) MakePair("DENSITY_VELOCITY", DENSITY_VELOCITY)
        MakePair("STATIC_PRESSURE", STATIC_PRESSURE) MakePair("TOTAL_SUPERSONIC_INFLOW", TOTAL_SUPERSONIC_INFLOW)
            MakePair("STATIC_SUPERSONIC_INFLOW_PT", STATIC_SUPERSONIC_INFLOW_PT)
                MakePair("STATIC_SUPERSONIC_INFLOW_PD", STATIC_SUPERSONIC_INFLOW_PD) MakePair("MIXING_IN", MIXING_IN)
                    MakePair("MIXING_OUT", MIXING_OUT) MakePair("MIXING_IN_1D", MIXING_IN_1D)
                        MakePair("MIXING_OUT_1D", MIXING_OUT_1D) MakePair("SUPERSONIC_OUTFLOW", SUPERSONIC_OUTFLOW)
                            MakePair("RADIAL_EQUILIBRIUM", RADIAL_EQUILIBRIUM)
                                MakePair("TOTAL_CONDITIONS_PT_1D", TOTAL_CONDITIONS_PT_1D)
                                    MakePair("STATIC_PRESSURE_1D", STATIC_PRESSURE_1D)
                                        MakePair("MASS_FLOW_OUTLET", MASS_FLOW_OUTLET)};

/*!
 * \brief Types of wall species boundary conditions.
 */
enum class WallSpeciesType {
  FLUX, /*!< \brief Neumann flux boundary condition for wall species. */
  VALUE /*!< \brief Dirichlet value boundary condition for wall species. */
};
static const MapType<std::string, WallSpeciesType> WALL_MAP = {MakePair("FLUX", WallSpeciesType::FLUX)
                                                                   MakePair("VALUE", WallSpeciesType::VALUE)};

/*!
 * \brief Types of mixing process for averaging quantities at the boundaries.
 */
enum AverageprocessType {
  ALGEBRAIC = 1, /*!< \brief an algebraic average is computed at the boundary of interest. */
  AREA = 2,      /*!< \brief an area average is computed at the boundary of interest. */
  MIXEDOUT = 3,  /*!< \brief an mixed-out average is computed at the boundary of interest. */
  MASSFLUX = 4   /*!< \brief a mass flow average is computed at the boundary of interest. */
};
static const MapType<std::string, AverageprocessType> AVERAGE_PROCESS_MAP = {MakePair("ALGEBRAIC", ALGEBRAIC) MakePair(
    "AREA", AREA) MakePair("MIXEDOUT", MIXEDOUT) MakePair("MASSFLUX", MASSFLUX)};

/*!
 * \brief Types of mixing process for averaging quantities at the boundaries.
 */
enum MixingplaneInterfaceType {
  MATCHING = 1,            /*!< \brief an algebraic average is computed at the boundary of interest. */
  NEAREST_SPAN = 2,        /*!< \brief an area average is computed at the boundary of interest. */
  LINEAR_INTERPOLATION = 3 /*!< \brief an mixed-out average is computed at the boundary of interest. */
};
static const MapType<std::string, MixingplaneInterfaceType> MIXING_PLANE_INTERFACE_MAP = {
    MakePair("MATCHING", MATCHING) MakePair("NEAREST_SPAN", NEAREST_SPAN)
        MakePair("LINEAR_INTERPOLATION", LINEAR_INTERPOLATION)};

/*!
 * \brief this option allow to compute the span-wise section in different ways.
 */
enum SpanwiseType {
  AUTOMATIC = 1, /*!< \brief number of span-wise section are computed automatically */
  EQUISPACED = 2 /*!< \brief number of span-wise section are specified from the user */
};
static const MapType<std::string, SpanwiseType> SPAN_WISE_MAP = {MakePair("AUTOMATIC", AUTOMATIC)
                                                                     MakePair("EQUISPACED", EQUISPACED)};

/*!
 * \brief Types of mixing process for averaging quantities at the boundaries.
 */
enum class TurbomachineryType {
  AXIAL,             /*!< \brief axial turbomachinery. */
  CENTRIFUGAL,       /*!< \brief centrifugal turbomachinery. */
  CENTRIPETAL,       /*!< \brief centripetal turbomachinery. */
  CENTRIPETAL_AXIAL, /*!< \brief mixed flow turbine. */
  AXIAL_CENTRIFUGAL  /*!< \brief mixed flow turbine. */
};
static const MapType<std::string, TurbomachineryType> TURBO_MACHINERY_MAP = {
    MakePair("AXIAL", TurbomachineryType::AXIAL) MakePair("CENTRIFUGAL", TurbomachineryType::CENTRIFUGAL)
        MakePair("CENTRIPETAL", TurbomachineryType::CENTRIPETAL)
            MakePair("CENTRIPETAL_AXIAL", TurbomachineryType::CENTRIPETAL_AXIAL)
                MakePair("AXIAL_CENTRIFUGAL", TurbomachineryType::AXIAL_CENTRIFUGAL)};

/*!
 * \brief Types of Turbomachinery performance Type.
 */
enum class TurboPerfKind {
  TURBINE,    /*!< \brief Turbine Performance. */
  COMPRESSOR, /*!< \brief Compressor Performance. */
  PROPELLOR   /*!< \brief Propellor Performance. */
};
static const MapType<std::string, TurboPerfKind> TURBO_PERF_KIND_MAP = {
    MakePair("TURBINE", TurboPerfKind::TURBINE) MakePair("COMPRESSOR", TurboPerfKind::COMPRESSOR)
        MakePair("PROPELLOR", TurboPerfKind::PROPELLOR)};

/*!
 * \brief Types of Turbomachinery interfaces.
 */
enum class TurboInterfaceKind {
  MIXING_PLANE = EnumTransfer::MIXING_PLANE,
  FROZEN_ROTOR = EnumTransfer::SLIDING_INTERFACE,
};
static const MapType<std::string, TurboInterfaceKind> TURBO_INTERFACE_KIND_MAP = {MakePair(
    "MIXING_PLANE", TurboInterfaceKind::MIXING_PLANE) MakePair("FROZEN_ROTOR", TurboInterfaceKind::FROZEN_ROTOR)};

/*!
 * \brief Types of Turbomachinery performance flag.
 */
enum TurboMarkerType {
  INFLOW = 1, /*!< \brief flag for inflow marker for compute turboperformance. */
  OUTFLOW = 2 /*!< \brief flag for outflow marker for compute turboperformance. */
};

enum class RampType {
  GRID,     /*!< \brief flag for rotational/translational ramps */
  BOUNDARY, /*!< \brief flag for pressure/mass flow ramps*/
  MUSCL     /*!< \brief flag for MUSCL ramps */
};

enum class MusclRampType {
  ITERATION,      /*!< \brief flag for linear iteration-based ramp */
  SMOOTH_FUNCTION /*!< \brief flag for smooth cosine ramp */
};

static const MapType<std::string, MusclRampType> MUSCL_RAMP_MAP = {
    MakePair("ITERATION", MusclRampType::ITERATION) MakePair("SMOOTH_FUNCTION", MusclRampType::SMOOTH_FUNCTION)};

/*!
 * \brief Coefficients of the ramp specified in the config, ordered by index in the config
 */
enum RampCoeff {
  INITIAL_VALUE = 0, /*!< \brief intial value of the ramp */
  UPDATE_FREQ = 1,   /*<! \brief update frequency of the ramp */
  FINAL_ITER = 2     /*<! \brief final iteration of the ramp */
};

/*!
 * \brief Types inlet boundary treatments
 */
enum class InletType {
  TOTAL_CONDITIONS, /*!< \brief User specifies total pressure, total temperature, and flow direction. */
  MASS_FLOW,        /*!< \brief User specifies density and velocity (mass flow). */
  INPUT_FILE,       /*!< \brief User specifies an input file. */
  VELOCITY_INLET,   /*!< \brief Velocity inlet for an incompressible flow. */
  PRESSURE_INLET,   /*!< \brief Total pressure inlet for an incompressible flow. */
};
static const MapType<std::string, InletType> INLET_MAP = {
    MakePair("TOTAL_CONDITIONS", InletType::TOTAL_CONDITIONS) MakePair("MASS_FLOW", InletType::MASS_FLOW)
        MakePair("INPUT_FILE", InletType::INPUT_FILE) MakePair("VELOCITY_INLET", InletType::VELOCITY_INLET)
            MakePair("PRESSURE_INLET", InletType::PRESSURE_INLET)};

/*!
 * \brief Types outlet boundary treatments
 */
enum class IncOutletType {
  PRESSURE_OUTLET,  /*!< \brief Gauge pressure outlet for incompressible flow */
  MASS_FLOW_OUTLET, /*!< \brief Mass flow outlet for incompressible flow. */
};
static const MapType<std::string, IncOutletType> INC_OUTLET_MAP = {MakePair(
    "PRESSURE_OUTLET", IncOutletType::PRESSURE_OUTLET) MakePair("MASS_FLOW_OUTLET", IncOutletType::MASS_FLOW_OUTLET)};

/*!
 * \brief Types engine inflow boundary treatments
 */
enum EngineInflowType {
  FAN_FACE_MACH = 1,    /*!< \brief User specifies fan face mach number. */
  FAN_FACE_MDOT = 2,    /*!< \brief User specifies Static pressure. */
  FAN_FACE_PRESSURE = 3 /*!< \brief User specifies Static pressure. */
};
static const MapType<std::string, EngineInflowType> ENGINE_INFLOW_MAP = {
    MakePair("FAN_FACE_MACH", FAN_FACE_MACH) MakePair("FAN_FACE_MDOT", FAN_FACE_MDOT)
        MakePair("FAN_FACE_PRESSURE", FAN_FACE_PRESSURE)};

/*!
 * \brief Types actuator disk boundary treatments
 */
enum ActdiskType {
  VARIABLES_JUMP = 1,    /*!< \brief User specifies the variables jump. */
  BC_THRUST = 2,         /*!< \brief User specifies the BC thrust. */
  NET_THRUST = 3,        /*!< \brief User specifies the Net thrust. */
  DRAG_MINUS_THRUST = 4, /*!< \brief User specifies the D-T. */
  MASSFLOW = 5,          /*!< \brief User specifies the massflow. */
  POWER = 6,             /*!< \brief User specifies the power. */
  VARIABLE_LOAD = 7,     /*!< \brief User specifies the load distribution. */
  BLADE_ELEMENT = 8      /*!< \brief User specifies to use Blade element method. */
};
static const MapType<std::string, ActdiskType> ACT_DISK_MAP = {
    MakePair("VARIABLES_JUMP", VARIABLES_JUMP) MakePair("BC_THRUST", BC_THRUST) MakePair("NET_THRUST", NET_THRUST)
        MakePair("DRAG_MINUS_THRUST", DRAG_MINUS_THRUST) MakePair("MASSFLOW", MASSFLOW) MakePair("POWER", POWER)
            MakePair("VARIABLE_LOAD", VARIABLE_LOAD) MakePair("BLADE_ELEMENT", BLADE_ELEMENT)};

/*!
 * \brief types of wall boundary condition - smooth or rough
 */
enum class WallType {
  SMOOTH, /*!< \brief Smooth wall */
  ROUGH,  /*!< \brief Rough wall */
};

/*!
 * \brief Types of objective functions
 */
enum EnumObjective {
  DRAG_COEFFICIENT = 1,            /*!< \brief Drag objective function definition. */
  LIFT_COEFFICIENT = 2,            /*!< \brief Lift objective function definition. */
  SIDEFORCE_COEFFICIENT = 3,       /*!< \brief Side force objective function definition. */
  EFFICIENCY = 4,                  /*!< \brief Efficiency objective function definition. */
  INVERSE_DESIGN_PRESSURE = 5,     /*!< \brief Pressure objective function definition (inverse design). */
  INVERSE_DESIGN_HEATFLUX = 6,     /*!< \brief Heat flux objective function definition (inverse design). */
  TOTAL_HEATFLUX = 7,              /*!< \brief Total heat flux. */
  MAXIMUM_HEATFLUX = 8,            /*!< \brief Maximum heat flux. */
  AVG_TEMPERATURE = 70,            /*!< \brief Total averaged temperature. */
  MOMENT_X_COEFFICIENT = 9,        /*!< \brief Pitching moment objective function definition. */
  MOMENT_Y_COEFFICIENT = 10,       /*!< \brief Rolling moment objective function definition. */
  MOMENT_Z_COEFFICIENT = 11,       /*!< \brief Yawing objective function definition. */
  EQUIVALENT_AREA = 12,            /*!< \brief Equivalent area objective function definition. */
  NEARFIELD_PRESSURE = 13,         /*!< \brief NearField Pressure objective function definition. */
  FORCE_X_COEFFICIENT = 14,        /*!< \brief X-direction force objective function definition. */
  FORCE_Y_COEFFICIENT = 15,        /*!< \brief Y-direction force objective function definition. */
  FORCE_Z_COEFFICIENT = 16,        /*!< \brief Z-direction force objective function definition. */
  THRUST_COEFFICIENT = 17,         /*!< \brief Thrust objective function definition. */
  TORQUE_COEFFICIENT = 18,         /*!< \brief Torque objective function definition. */
  FIGURE_OF_MERIT = 19,            /*!< \brief Rotor Figure of Merit objective function definition. */
  BUFFET_SENSOR = 20,              /*!< \brief Sensor for detecting separation. */
  SURFACE_TOTAL_PRESSURE = 28,     /*!< \brief Total Pressure objective function definition. */
  SURFACE_STATIC_PRESSURE = 29,    /*!< \brief Static Pressure objective function definition. */
  SURFACE_STATIC_TEMPERATURE = 57, /*!< \brief Static Temperature objective function definition. */
  SURFACE_MASSFLOW = 30,           /*!< \brief Mass Flow Rate objective function definition. */
  SURFACE_MACH = 51,               /*!< \brief Mach number objective function definition. */
  SURFACE_UNIFORMITY = 52,         /*!< \brief Flow uniformity objective function definition. */
  SURFACE_SECONDARY = 53,          /*!< \brief Secondary flow strength objective function definition. */
  SURFACE_MOM_DISTORTION = 54,     /*!< \brief Momentum distortion objective function definition. */
  SURFACE_SECOND_OVER_UNIFORM =
      55, /*!< \brief Secondary over uniformity (relative secondary strength) objective function definition. */
  SURFACE_PRESSURE_DROP = 56,    /*!< \brief Pressure drop objective function definition. */
  SURFACE_SPECIES_0 = 58,        /*!< \brief Surface Avg. Species_0 objective function definition. */
  SURFACE_SPECIES_VARIANCE = 59, /*!< \brief Species Variance objective function definition. */
  CUSTOM_OBJFUNC = 31,           /*!< \brief Custom objective function definition. */
  REFERENCE_GEOMETRY = 60,       /*!< \brief Norm of displacements with respect to target geometry. */
  REFERENCE_NODE = 61, /*!< \brief Objective function defined as the difference of a particular node respect to a
                          reference position. */
  VOLUME_FRACTION =
      62, /*!< \brief Volume average physical density, for material-based topology optimization applications. */
  TOPOL_DISCRETENESS = 63,  /*!< \brief Measure of the discreteness of the current topology. */
  TOPOL_COMPLIANCE = 64,    /*!< \brief Measure of the discreteness of the current topology. */
  STRESS_PENALTY = 65,      /*!< \brief Penalty function of VM stresses above a maximum value. */
  ENTROPY_GENERATION = 80,  /*!< \brief Entropy generation turbomachinery objective function. */
  TOTAL_PRESSURE_LOSS = 81, /*!< \brief Total pressure loss turbomachinery objective function. */
  KINETIC_ENERGY_LOSS = 82  /*!< \breif Kinetic energy loss coefficient turbomachinery objective function. */
};
static const MapType<std::string, EnumObjective> OBJECTIVE_MAP = {
    MakePair("DRAG", DRAG_COEFFICIENT) MakePair("LIFT", LIFT_COEFFICIENT) MakePair("SIDEFORCE", SIDEFORCE_COEFFICIENT)
        MakePair("EFFICIENCY", EFFICIENCY) MakePair("INVERSE_DESIGN_PRESSURE", INVERSE_DESIGN_PRESSURE)
            MakePair("INVERSE_DESIGN_HEATFLUX", INVERSE_DESIGN_HEATFLUX) MakePair("MOMENT_X", MOMENT_X_COEFFICIENT)
                MakePair("MOMENT_Y", MOMENT_Y_COEFFICIENT) MakePair("MOMENT_Z", MOMENT_Z_COEFFICIENT) MakePair(
                    "EQUIVALENT_AREA", EQUIVALENT_AREA) MakePair("NEARFIELD_PRESSURE", NEARFIELD_PRESSURE)
                    MakePair("FORCE_X", FORCE_X_COEFFICIENT) MakePair("FORCE_Y", FORCE_Y_COEFFICIENT) MakePair(
                        "FORCE_Z", FORCE_Z_COEFFICIENT) MakePair("THRUST", THRUST_COEFFICIENT)
                        MakePair("TORQUE", TORQUE_COEFFICIENT) MakePair("TOTAL_HEATFLUX", TOTAL_HEATFLUX) MakePair(
                            "MAXIMUM_HEATFLUX", MAXIMUM_HEATFLUX) MakePair("AVG_TEMPERATURE", AVG_TEMPERATURE)
                            MakePair("FIGURE_OF_MERIT", FIGURE_OF_MERIT) MakePair("BUFFET", BUFFET_SENSOR) MakePair(
                                "SURFACE_TOTAL_PRESSURE", SURFACE_TOTAL_PRESSURE) MakePair("SURFACE_STATIC_PRESSURE",
                                                                                           SURFACE_STATIC_PRESSURE)
                                MakePair("SURFACE_STATIC_TEMPERATURE", SURFACE_STATIC_TEMPERATURE) MakePair(
                                    "SURFACE_MASSFLOW", SURFACE_MASSFLOW) MakePair("SURFACE_MACH", SURFACE_MACH)
                                    MakePair("SURFACE_UNIFORMITY", SURFACE_UNIFORMITY) MakePair(
                                        "SURFACE_SECONDARY", SURFACE_SECONDARY) MakePair("SURFACE_MOM_DISTORTION",
                                                                                         SURFACE_MOM_DISTORTION)
                                        MakePair("SURFACE_SECOND_OVER_UNIFORM", SURFACE_SECOND_OVER_UNIFORM) MakePair(
                                            "SURFACE_PRESSURE_DROP",
                                            SURFACE_PRESSURE_DROP) MakePair("SURFACE_SPECIES_0", SURFACE_SPECIES_0)
                                            MakePair("SURFACE_SPECIES_VARIANCE", SURFACE_SPECIES_VARIANCE)
                                                MakePair("CUSTOM_OBJFUNC", CUSTOM_OBJFUNC) MakePair(
                                                    "REFERENCE_GEOMETRY", REFERENCE_GEOMETRY) MakePair("REFERENCE_NODE",
                                                                                                       REFERENCE_NODE)
                                                    MakePair("VOLUME_FRACTION", VOLUME_FRACTION) MakePair(
                                                        "TOPOL_DISCRETENESS", TOPOL_DISCRETENESS)
                                                        MakePair("TOPOL_COMPLIANCE", TOPOL_COMPLIANCE) MakePair(
                                                            "STRESS_PENALTY", STRESS_PENALTY)
                                                            MakePair("ENTROPY_GENERATION", ENTROPY_GENERATION) MakePair(
                                                                "TOTAL_PRESSURE_LOSS", TOTAL_PRESSURE_LOSS)
                                                                MakePair("KINETIC_ENERGY_LOSS", KINETIC_ENERGY_LOSS)};

/*!
 * \brief Types of grid file formats
 */
enum EnumGrid {
  SU2 = 1,       /*!< \brief SU2 ascii format. */
  SU2_BIN = 2,   /*!< \brief SU2 binary format. */
  CGNS_GRID = 3, /*!< \brief CGNS format for the computational grid. */
  RECTANGLE = 4, /*!< \brief 2D rectangular mesh with N x M points of size Lx x Ly. */
  BOX = 5        /*!< \brief 3D box mesh with N x M x L points of size Lx x Ly x Lz. */
};
static const MapType<std::string, EnumGrid> INPUT_MAP = {
    MakePair("SU2", EnumGrid::SU2) MakePair("SU2B", EnumGrid::SU2_BIN) MakePair("CGNS", EnumGrid::CGNS_GRID)
        MakePair("RECTANGLE", EnumGrid::RECTANGLE) MakePair("BOX", EnumGrid::BOX)};
static const MapType<std::string, EnumGrid> OUTPUT_MESH_MAP = {MakePair("SU2", EnumGrid::SU2)
                                                                   MakePair("SU2B", EnumGrid::SU2_BIN)};

/*!
 * \brief Type of solution output file formats
 */
enum class OutputType {
  TECPLOT_ASCII,                  /*!< \brief Tecplot format for the solution output. */
  TECPLOT_BINARY,                 /*!< \brief Tecplot binary format for the solution output. */
  SURFACE_TECPLOT_ASCII,          /*!< \brief Tecplot format for the solution output. */
  SURFACE_TECPLOT_BINARY,         /*!< \brief Tecplot binary format for the solution output. */
  CSV,                            /*!< \brief Comma-separated values format for the solution output. */
  SURFACE_CSV,                    /*!< \brief Comma-separated values format for the solution output. */
  PARAVIEW_ASCII,                 /*!< \brief Paraview ASCII format for the solution output. */
  PARAVIEW_LEGACY_BINARY,         /*!< \brief Paraview binary format for the solution output. */
  SURFACE_PARAVIEW_ASCII,         /*!< \brief Paraview ASCII format for the solution output. */
  SURFACE_PARAVIEW_LEGACY_BINARY, /*!< \brief Paraview binary format for the solution output. */
  MESH,                           /*!< \brief SU2 ASCII mesh format. */
  MESH_BINARY,                    /*!< \brief SU2 binary mesh format. */
  RESTART_BINARY,                 /*!< \brief SU2 binary restart format. */
  RESTART_ASCII,                  /*!< \brief SU2 ASCII restart format. */
  PARAVIEW_XML,                   /*!< \brief Paraview XML with binary data format */
  SURFACE_PARAVIEW_XML,           /*!< \brief Surface Paraview XML with binary data format */
  PARAVIEW_MULTIBLOCK,            /*!< \brief Paraview XML Multiblock */
  CGNS,                           /*!< \brief CGNS format. */
  SURFACE_CGNS,                   /*!< \brief CGNS format. */
  STL_ASCII,                      /*!< \brief STL ASCII format for surface solution output. */
  STL_BINARY,                     /*!< \brief STL binary format for surface solution output. Not implemented yet. */
};
static const MapType<std::string, OutputType> OUTPUT_MAP = {
    MakePair("TECPLOT_ASCII", OutputType::TECPLOT_ASCII) MakePair("TECPLOT", OutputType::TECPLOT_BINARY)
        MakePair("SURFACE_TECPLOT_ASCII", OutputType::SURFACE_TECPLOT_ASCII)
            MakePair("SURFACE_TECPLOT", OutputType::SURFACE_TECPLOT_BINARY) MakePair("CSV", OutputType::CSV)
                MakePair("SURFACE_CSV", OutputType::SURFACE_CSV) MakePair("PARAVIEW_ASCII", OutputType::PARAVIEW_ASCII)
                    MakePair("PARAVIEW_LEGACY", OutputType::PARAVIEW_LEGACY_BINARY)
                        MakePair("SURFACE_PARAVIEW_ASCII", OutputType::SURFACE_PARAVIEW_ASCII)
                            MakePair("SURFACE_PARAVIEW_LEGACY", OutputType::SURFACE_PARAVIEW_LEGACY_BINARY)
                                MakePair("PARAVIEW", OutputType::PARAVIEW_XML)
                                    MakePair("SURFACE_PARAVIEW", OutputType::SURFACE_PARAVIEW_XML)
                                        MakePair("PARAVIEW_MULTIBLOCK", OutputType::PARAVIEW_MULTIBLOCK) MakePair(
                                            "MESH", OutputType::MESH) MakePair("MESH_BINARY", OutputType::MESH_BINARY)
                                            MakePair("RESTART_ASCII", OutputType::RESTART_ASCII)
                                                MakePair("RESTART", OutputType::RESTART_BINARY)
                                                    MakePair("CGNS", OutputType::CGNS)
                                                        MakePair("SURFACE_CGNS", OutputType::SURFACE_CGNS)
                                                            MakePair("STL_ASCII", OutputType::STL_ASCII)
                                                                MakePair("STL_BINARY", OutputType::STL_BINARY)};

/*!
 * \brief Return true if format is one of the Paraview options.
 */
inline bool IsParaview(OutputType format) {
  switch (format) {
    case OutputType::PARAVIEW_ASCII:
    case OutputType::PARAVIEW_LEGACY_BINARY:
    case OutputType::SURFACE_PARAVIEW_ASCII:
    case OutputType::SURFACE_PARAVIEW_LEGACY_BINARY:
    case OutputType::PARAVIEW_XML:
    case OutputType::SURFACE_PARAVIEW_XML:
    case OutputType::PARAVIEW_MULTIBLOCK:
      return true;
    default:
      return false;
  }
}

/*!
 * \brief Return true if format is one of the Tecplot options.
 */
inline bool IsTecplot(OutputType format) {
  switch (format) {
    case OutputType::TECPLOT_ASCII:
    case OutputType::TECPLOT_BINARY:
    case OutputType::SURFACE_TECPLOT_ASCII:
    case OutputType::SURFACE_TECPLOT_BINARY:
      return true;
    default:
      return false;
  }
}

/*!
 * \brief Type of solution output file formats
 */
enum class TabOutput {
  TAB_CSV,    /*!< \brief Comma-separated values format for the solution output. */
  TAB_TECPLOT /*!< \brief Tecplot format for the solution output. */
};
static const MapType<std::string, TabOutput> TAB_OUTPUT_MAP = {MakePair("CSV", TabOutput::TAB_CSV)
                                                                   MakePair("TECPLOT", TabOutput::TAB_TECPLOT)};

/*!
 * \brief Floating-point type of the fields of the volume and surface files (CGNS and Paraview XML).
 */
enum class VolumeOutputPrecision {
  SINGLE, /*!< \brief Single precision (float). */
  DOUBLE  /*!< \brief Double precision (double). */
};
static const MapType<std::string, VolumeOutputPrecision> VOLUME_OUTPUT_PRECISION_MAP = {
    MakePair("SINGLE", VolumeOutputPrecision::SINGLE) MakePair("DOUBLE", VolumeOutputPrecision::DOUBLE)};

/*!
 * \brief Type of volume sensitivity file formats (inout to SU2_DOT)
 */
enum EnumSensitivity {
  SU2_NATIVE = 1, /*!< \brief SU2 native binary format for the volume sensitivity input. */
  UNORDERED_ASCII =
      2 /*!< \brief Unordered ASCII list (x,y,z,dJ/dx,dJ/dy/dJ/dz) format for the volume sensitivity input. */
};
static const MapType<std::string, EnumSensitivity> SENSITIVITY_MAP = {MakePair("SU2_NATIVE", SU2_NATIVE)
                                                                          MakePair("UNORDERED_ASCII", UNORDERED_ASCII)};

/*!
 * \brief Type of jump definition
 */
enum JumpDefinition {
  DIFFERENCE = 1, /*!< \brief Jump given by a difference in values. */
  RATIO = 2       /*!< \brief Jump given by a ratio. */
};
static const MapType<std::string, JumpDefinition> JUMP_MAP = {MakePair("DIFFERENCE", DIFFERENCE)
                                                                  MakePair("RATIO", RATIO)};

/*!
 * \brief Type of multigrid cycle
 */
enum class MgCycle {
  V,    /*!< \brief V-cycle multigrid solver. */
  W,    /*!< \brief W-cycle multigrid solver. */
  FULL, /*!< \brief Full multigrid (FMG) solver. */
};

static const MapType<std::string, MgCycle> MG_CYCLE_MAP = {
    MakePair("V_CYCLE", MgCycle::V) MakePair("W_CYCLE", MgCycle::W) MakePair("FULLMG_CYCLE", MgCycle::FULL)};
/*!
 * \brief Types of design parameterizations
 */
enum EnumParam {
  NO_DEFORMATION = 0,        /*!< \brief No deformation. */
  TRANSLATION = 1,           /*!< \brief Surface movement as design variable. */
  ROTATION = 2,              /*!< \brief Surface rotation as design variable. */
  SCALE = 3,                 /*!< \brief Surface rotation as design variable. */
  FFD_SETTING = 10,          /*!< \brief No surface deformation. */
  FFD_CONTROL_POINT = 11,    /*!< \brief Free form deformation for 3D design (change a control point). */
  FFD_NACELLE = 12,          /*!< \brief Free form deformation for 3D design (change a control point). */
  FFD_GULL = 13,             /*!< \brief Free form deformation for 3D design (change a control point). */
  FFD_CAMBER = 14,           /*!< \brief Free form deformation for 3D design (camber change). */
  FFD_TWIST = 15,            /*!< \brief Free form deformation for 3D design (change the twist angle of a section). */
  FFD_THICKNESS = 16,        /*!< \brief Free form deformation for 3D design (thickness change). */
  FFD_ROTATION = 18,         /*!< \brief Free form deformation for 3D design (rotation around a line). */
  FFD_CONTROL_POINT_2D = 19, /*!< \brief Free form deformation for 2D design (change a control point). */
  FFD_CAMBER_2D = 20,        /*!< \brief Free form deformation for 3D design (camber change). */
  FFD_THICKNESS_2D = 21,     /*!< \brief Free form deformation for 3D design (thickness change). */
  FFD_CONTROL_SURFACE = 23,  /*!< \brief Free form deformation for 3D design (control surface). */
  FFD_ANGLE_OF_ATTACK = 24,  /*!< \brief Angle of attack for FFD problem. */
  HICKS_HENNE = 30,          /*!< \brief Hicks-Henne bump function for airfoil deformation. */
  PARABOLIC = 31,            /*!< \brief Parabolic airfoil definition as design variables. */
  NACA_4DIGITS = 32,         /*!< \brief The four digits NACA airfoil family as design variables. */
  AIRFOIL = 33,              /*!< \brief Airfoil definition as design variables. */
  CST = 34,                  /*!< \brief CST method with Kulfan parameters for airfoil deformation. */
  SURFACE_BUMP = 35,         /*!< \brief Surfacebump function for flat surfaces deformation. */
  SURFACE_FILE = 36,         /*!< \brief Nodal coordinates for surface set using a file (external parameterization). */
  HICKS_HENNE_CAMBER = 37,   /*!< \brief Hicks-Henne bump function for camber line deformation. */
  DV_EFIELD = 40,            /*!< \brief Electric field in deformable membranes. */
  DV_YOUNG = 41,
  DV_POISSON = 42,
  DV_RHO = 43,
  DV_RHO_DL = 44,
  TRANSLATE_GRID = 50,  /*!< \brief Translate the volume grid. */
  ROTATE_GRID = 51,     /*!< \brief Rotate the volume grid */
  SCALE_GRID = 52,      /*!< \brief Scale the volume grid. */
  ANGLE_OF_ATTACK = 101 /*!< \brief Angle of attack for airfoils. */
};
static const MapType<std::string, EnumParam> PARAM_MAP = {
    MakePair("FFD_SETTING", FFD_SETTING) MakePair("FFD_CONTROL_POINT_2D", FFD_CONTROL_POINT_2D)
        MakePair("FFD_ANGLE_OF_ATTACK", FFD_ANGLE_OF_ATTACK) MakePair("FFD_CAMBER_2D", FFD_CAMBER_2D) MakePair(
            "FFD_THICKNESS_2D", FFD_THICKNESS_2D) MakePair("HICKS_HENNE", HICKS_HENNE)
            MakePair("HICKS_HENNE_CAMBER", HICKS_HENNE_CAMBER) MakePair("SURFACE_BUMP", SURFACE_BUMP) MakePair(
                "ANGLE_OF_ATTACK", ANGLE_OF_ATTACK) MakePair("NACA_4DIGITS", NACA_4DIGITS)
                MakePair("TRANSLATION", TRANSLATION) MakePair("ROTATION", ROTATION) MakePair("SCALE", SCALE) MakePair(
                    "FFD_CONTROL_POINT", FFD_CONTROL_POINT) MakePair("FFD_ROTATION", FFD_ROTATION)
                    MakePair("FFD_CONTROL_SURFACE", FFD_CONTROL_SURFACE) MakePair("FFD_NACELLE", FFD_NACELLE) MakePair(
                        "FFD_GULL", FFD_GULL) MakePair("FFD_TWIST", FFD_TWIST) MakePair("FFD_CAMBER", FFD_CAMBER)
                        MakePair("FFD_THICKNESS", FFD_THICKNESS) MakePair("PARABOLIC", PARABOLIC)
                            MakePair("AIRFOIL", AIRFOIL) MakePair("SURFACE_FILE", SURFACE_FILE)
                                MakePair("NO_DEFORMATION", NO_DEFORMATION) MakePair("CST", CST)
                                    MakePair("ELECTRIC_FIELD", DV_EFIELD) MakePair("YOUNG_MODULUS", DV_YOUNG) MakePair(
                                        "POISSON_RATIO", DV_POISSON) MakePair("STRUCTURAL_DENSITY", DV_RHO)
                                        MakePair("DEAD_WEIGHT", DV_RHO_DL) MakePair("TRANSLATE_GRID", TRANSLATE_GRID)
                                            MakePair("ROTATE_GRID", ROTATE_GRID) MakePair("SCALE_GRID", SCALE_GRID)};

/*!
 * \brief Types of FFD Blending function
 */
enum EnumFfdBlending {
  BSPLINE_UNIFORM = 0, /*!< \brief BSpline blending */
  BEZIER = 1,          /*!< \brief Bezier blending */
};
static const MapType<std::string, EnumFfdBlending> BLENDING_MAP = {MakePair("BSPLINE_UNIFORM", BSPLINE_UNIFORM)
                                                                       MakePair("BEZIER", BEZIER)};

/*!
 * \brief Types of solvers for solving linear systems
 */
enum EnumLinearSolver {
  CONJUGATE_GRADIENT, /*!< \brief Preconditionated conjugate gradient method for grid deformation. */
  BCGSTAB,            /*!< \brief BCGSTAB - Biconjugate Gradient Stabilized Method (main solver). */
  FGMRES,             /*!< \brief Flexible Generalized Minimal Residual method. */
  RESTARTED_FGMRES,   /*!< \brief Flexible Generalized Minimal Residual method with restart. */
  FGCRODR,     /*!< \brief Flexible Generalized Conjugate Residual Method with Inner Orthogonalization and Deflated
                  Restarting. */
  SMOOTHER,    /*!< \brief Iterative smoother. */
  PASTIX_LDLT, /*!< \brief PaStiX LDLT (complete) factorization. */
  PASTIX_LU,   /*!< \brief PaStiX LU (complete) factorization. */
};
static const MapType<std::string, EnumLinearSolver> LINEAR_SOLVER_MAP = {
    MakePair("CONJUGATE_GRADIENT", CONJUGATE_GRADIENT) MakePair("BCGSTAB", BCGSTAB) MakePair("FGMRES", FGMRES)
        MakePair("RESTARTED_FGMRES", RESTARTED_FGMRES) MakePair("FGCRODR", FGCRODR) MakePair("SMOOTHER", SMOOTHER)
            MakePair("PASTIX_LDLT", PASTIX_LDLT) MakePair("PASTIX_LU", PASTIX_LU)};

/*!
 * \brief Inner solver for nested linear solver, only compatible with "flexible" linear solvers.
 */
enum class LinearSolverInner {
  NONE,     /*!< \brief Do not use a nested linear solver. */
  BCGSTAB,  /*!< \brief Use BCGSTAB as the preconditioning linear solver. */
  SMOOTHER, /*!< \brief Iterative smoother. */
};
static const MapType<std::string, LinearSolverInner> INNER_LINEAR_SOLVER_MAP = {
    MakePair("NONE", LinearSolverInner::NONE) MakePair("BCGSTAB", LinearSolverInner::BCGSTAB)
        MakePair("SMOOTHER", LinearSolverInner::SMOOTHER)};

/*!
 * \brief Types surface continuity at the intersection with the FFD
 */
enum EnumFfdContinuity {
  DERIVATIVE_NONE = 0, /*!< \brief No derivative continuity. */
  DERIVATIVE_1ST = 1,  /*!< \brief First derivative continuity. */
  DERIVATIVE_2ND = 2,  /*!< \brief Second derivative continuity. */
  USER_INPUT = 3       /*!< \brief User input. */
};
static const MapType<std::string, EnumFfdContinuity> CONTINUITY_MAP = {
    MakePair("NO_DERIVATIVE", DERIVATIVE_NONE) MakePair("1ST_DERIVATIVE", DERIVATIVE_1ST)
        MakePair("2ND_DERIVATIVE", DERIVATIVE_2ND) MakePair("USER_INPUT", USER_INPUT)};

/*!
 * \brief Types of coordinates systems for the FFD
 */
enum EnumFfdCoordSystem {
  CARTESIAN = 0,   /*!< \brief Cartesian coordinate system. */
  CYLINDRICAL = 1, /*!< \brief Cylindrical coordinate system. */
  SPHERICAL = 2,   /*!< \brief Spherical coordinate system. */
  POLAR = 3        /*!< \brief Polar coordinate system. */
};
static const MapType<std::string, EnumFfdCoordSystem> COORD_SYSTEM_MAP = {MakePair("CARTESIAN", CARTESIAN) MakePair(
    "CYLINDRICAL", CYLINDRICAL) MakePair("SPHERICAL", SPHERICAL) MakePair("POLAR", POLAR)};

/*!
 * \brief Types of sensitivity smoothing
 */
enum EnumSensSmoothing {
  NO_SMOOTH = 0, /*!< \brief No smoothing. */
  SOBOLEV = 1,   /*!< \brief Sobolev gradient smoothing. */
  BIGRID = 2     /*!< \brief Bi-grid technique smoothing. */
};
static const MapType<std::string, EnumSensSmoothing> SENS_SMOOTHING_MAP = {
    MakePair("NONE", NO_SMOOTH) MakePair("SOBOLEV", SOBOLEV) MakePair("BIGRID", BIGRID)};

/*!
 * \brief Types of preconditioners for the linear solver
 */
enum EnumLinearSolverPrec {
  IDENTITY,   /*!< \brief No preconditioner. */
  JACOBI,     /*!< \brief Jacobi preconditioner. */
  LU_SGS,     /*!< \brief LU SGS preconditioner. */
  LINELET,    /*!< \brief Line implicit preconditioner. */
  ILU,        /*!< \brief ILU(k) preconditioner. */
  Q_LU_SGS,   /*!< \brief LU-SGS with quantized (int8) off-diagonal storage; L/U are never allocated as ScalarType. */
  Q_JACOBI,   /*!< \brief Jacobi with quantized (int8) off-diagonal storage; same matvec quantization as Q_LU_SGS,
                   the diagonal inverse is still computed and applied at full precision. */
  Q_IDENTITY, /*!< \brief No preconditioner, but the matrix-vector product still uses quantized (int8)
                   off-diagonal storage, same matvec quantization as Q_LU_SGS/Q_JACOBI. */
  PASTIX_ILU = 10, /*!< \brief PaStiX ILU(k) preconditioner. */
  PASTIX_LU_P,     /*!< \brief PaStiX LU as preconditioner. */
  PASTIX_LDLT_P,   /*!< \brief PaStiX LDLT as preconditioner. */
};
static const MapType<std::string, EnumLinearSolverPrec> LINEAR_SOLVER_PREC_MAP = {
    MakePair("NONE", IDENTITY) MakePair("IDENTITY", IDENTITY) MakePair("JACOBI", JACOBI) MakePair("LU_SGS", LU_SGS)
        MakePair("LINELET", LINELET) MakePair("ILU", ILU) MakePair("Q_LU_SGS", Q_LU_SGS) MakePair("Q_JACOBI", Q_JACOBI)
            MakePair("Q_IDENTITY", Q_IDENTITY) MakePair("PASTIX_ILU", PASTIX_ILU) MakePair("PASTIX_LU", PASTIX_LU_P)
                MakePair("PASTIX_LDLT", PASTIX_LDLT_P)};

/*!
 * \brief Types of analytic definitions for various geometries
 */
enum EnumGeoAnalytic {
  NO_GEO_ANALYTIC = 0,  /*!< \brief No analytic definition of the geometry. */
  NACA0012_AIRFOIL = 1, /*!< \brief Use the analytical definition of the NACA0012 for doing the grid adaptation. */
  NACA4412_AIRFOIL = 2, /*!< \brief Use the analytical definition of the NACA4412 for doing the grid adaptation. */
  CYLINDER = 3,         /*!< \brief Use the analytical definition of a cylinder for doing the grid adaptation. */
  BIPARABOLIC = 4 /*!< \brief Use the analytical definition of a biparabolic airfoil for doing the grid adaptation. */
};
static const MapType<std::string, EnumGeoAnalytic> GEO_ANALYTIC_MAP = {MakePair("NONE", NO_GEO_ANALYTIC) MakePair(
    "NACA0012_AIRFOIL", NACA0012_AIRFOIL) MakePair("NACA4412_AIRFOIL", NACA4412_AIRFOIL) MakePair("CYLINDER", CYLINDER)
                                                                           MakePair("BIPARABOLIC", BIPARABOLIC)};

/*!
 * \brief Types of axis orientation
 */
enum EnumGeoDescription {
  TWOD_AIRFOIL = 0, /*!< \brief Airfoil analysis. */
  WING = 1,         /*!< \brief Wing analysis. */
  FUSELAGE = 2,     /*!< \brief Fuselage analysis. */
  NACELLE = 3       /*!< \brief Nacelle analysis. */
};
static const MapType<std::string, EnumGeoDescription> GEO_DESCRIPTION_MAP = {MakePair("AIRFOIL", TWOD_AIRFOIL) MakePair(
    "WING", WING) MakePair("FUSELAGE", FUSELAGE) MakePair("NACELLE", NACELLE)};

/*!
 * \brief Types of schemes for unsteady computations
 */
enum class TimeMarching {
  STEADY,           /*!< \brief A steady computation. */
  TIME_STEPPING,    /*!< \brief Use a time stepping strategy for unsteady computations. */
  DT_STEPPING_1ST,  /*!< \brief Use a dual time stepping strategy for unsteady computations (1st order). */
  DT_STEPPING_2ND,  /*!< \brief Use a dual time stepping strategy for unsteady computations (2nd order). */
  ROTATIONAL_FRAME, /*!< \brief Use a rotational source term. */
  HARMONIC_BALANCE, /*!< \brief Use a harmonic balance source term. */
};
static const MapType<std::string, TimeMarching> TIME_MARCHING_MAP = {
    MakePair("NO", TimeMarching::STEADY) MakePair("TIME_STEPPING", TimeMarching::TIME_STEPPING)
        MakePair("DUAL_TIME_STEPPING-1ST_ORDER", TimeMarching::DT_STEPPING_1ST)
            MakePair("DUAL_TIME_STEPPING-2ND_ORDER", TimeMarching::DT_STEPPING_2ND)
                MakePair("HARMONIC_BALANCE", TimeMarching::HARMONIC_BALANCE)
                    MakePair("ROTATIONAL_FRAME", TimeMarching::ROTATIONAL_FRAME)};

/*!
 * \brief Types of element stiffnesses imposed for FEA mesh deformation
 */
enum EnumDeformStiffness {
  CONSTANT_STIFFNESS = 0, /*!< \brief Impose a constant stiffness for each element (steel). */
  INVERSE_VOLUME = 1, /*!< \brief Impose a stiffness for each element that is inversely proportional to cell volume. */
  SOLID_WALL_DISTANCE =
      2 /*!< \brief Impose a stiffness for each element that is proportional to the distance from the solid surface. */
};
static const MapType<std::string, EnumDeformStiffness> DEFORM_STIFFNESS_MAP = {
    MakePair("CONSTANT_STIFFNESS", CONSTANT_STIFFNESS) MakePair("INVERSE_VOLUME", INVERSE_VOLUME)
        MakePair("WALL_DISTANCE", SOLID_WALL_DISTANCE)};

/*!
 * \brief The direct differentation variables.
 */
enum EnumDirectdiffVar {
  NO_DERIVATIVE = 0,
  D_MACH = 1,        /*!< \brief Derivative w.r.t. the Mach number */
  D_AOA = 2,         /*!< \brief Derivative w.r.t. the angle of attack */
  D_PRESSURE = 3,    /*!< \brief Derivative w.r.t. the freestream pressure */
  D_TEMPERATURE = 4, /*!< \brief Derivative w.r.t. the freestream temperature */
  D_DENSITY = 5,     /*!< \brief Derivative w.r.t. the freestream density */
  D_TURB2LAM = 6,    /*!< \brief Derivative w.r.t. the turb2lam */
  D_SIDESLIP = 7,    /*!< \brief Derivative w.r.t. the sideslip angle */
  D_VISCOSITY = 8,   /*!< \brief Derivative w.r.t. the viscosity */
  D_REYNOLDS = 9,    /*!< \brief Derivative w.r.t. the reynolds number */
  D_DESIGN = 10,     /*!< \brief Derivative w.r.t. the design?? */
  D_YOUNG = 11,      /*!< \brief Derivative w.r.t. the Young's modulus */
  D_POISSON = 12,    /*!< \brief Derivative w.r.t. the Poisson's ratio */
  D_RHO = 13,        /*!< \brief Derivative w.r.t. the solid density (inertial) */
  D_RHO_DL = 14,     /*!< \brief Derivative w.r.t. the density for dead loads */
  D_EFIELD = 15      /*!< \brief Derivative w.r.t. the electric field */
};
static const MapType<std::string, EnumDirectdiffVar> DIRECT_DIFF_VAR_MAP = {
    MakePair("NONE", NO_DERIVATIVE) MakePair("MACH", D_MACH) MakePair("AOA", D_AOA) MakePair("PRESSURE", D_PRESSURE)
        MakePair("TEMPERATURE", D_TEMPERATURE) MakePair("DENSITY", D_DENSITY) MakePair("TURB2LAM", D_TURB2LAM)
            MakePair("SIDESLIP", D_SIDESLIP) MakePair("VISCOSITY", D_VISCOSITY) MakePair("REYNOLDS", D_REYNOLDS)
                MakePair("DESIGN_VARIABLES", D_DESIGN) MakePair("YOUNG_MODULUS", D_YOUNG)
                    MakePair("POISSON_RATIO", D_POISSON) MakePair("STRUCTURAL_DENSITY", D_RHO)
                        MakePair("STRUCTURAL_DEAD_LOAD", D_RHO_DL) MakePair("ELECTRIC_FIELD", D_EFIELD)};

/*!
 * \brief Types of tapes that can be checked in a tape debug run.
 */
enum class CheckTapeType {
  OBJECTIVE_FUNCTION, /*!< \brief Tape that only includes dependencies and objective function calculation. */
  FULL_SOLVER         /*!< \brief Tape that includes dependencies and all solvers. */
};
static const MapType<std::string, CheckTapeType> CHECK_TAPE_TYPE_MAP = {
    MakePair("OBJECTIVE_FUNCTION_TAPE", CheckTapeType::OBJECTIVE_FUNCTION)
        MakePair("FULL_SOLVER_TAPE", CheckTapeType::FULL_SOLVER)};

/*!
 * \brief Types of variables that can be checked for in a tape debug run.
 */
enum class CheckTapeVariables {
  SOLVER_VARIABLES, /*!< \brief A (debug) tag will be assigned to solver/conservative variables. */
  MESH_COORDINATES  /*!< \brief A (debug) tag will be assigned to solver/conservative variables and mesh coordinates. */
};
static const MapType<std::string, CheckTapeVariables> CHECK_TAPE_VARIABLES_MAP = {
    MakePair("SOLVER_VARIABLES", CheckTapeVariables::SOLVER_VARIABLES)
        MakePair("MESH_COORDINATES", CheckTapeVariables::MESH_COORDINATES)};

enum class RECORDING { CLEAR_INDICES, SOLUTION_VARIABLES, MESH_COORDS, MESH_DEFORM, SOLUTION_AND_MESH };

/*!
 * \brief Types of input file formats
 */
enum EnumInputRef {
  SU2_REF = 1,   /*!< \brief SU2 input format (from a restart). */
  CUSTOM_REF = 2 /*!< \brief CGNS input format for the computational grid. */
};
static const MapType<std::string, EnumInputRef> INPUT_REF_MAP = {MakePair("SU2", SU2_REF)
                                                                     MakePair("CUSTOM", CUSTOM_REF)};

/*!
 * \brief Vertex-based quantities exchanged during periodic marker communications.
 */
enum PeriodicQuantities {
  PERIODIC_NONE,       /*!< \brief No periodic communication required. */
  PERIODIC_VOLUME,     /*!< \brief Volume communication for summing total CV (periodic only). */
  PERIODIC_NEIGHBORS,  /*!< \brief Communication of the number of neighbors for centered schemes (periodic only). */
  PERIODIC_RESIDUAL,   /*!< \brief Residual and Jacobian communication (periodic only). */
  PERIODIC_LAPLACIAN,  /*!< \brief Undivided Laplacian communication for JST (periodic only). */
  PERIODIC_MAX_EIG,    /*!< \brief Maximum eigenvalue communication (periodic only). */
  PERIODIC_SENSOR,     /*!< \brief Dissipation sensor communication (periodic only). */
  PERIODIC_SOL_GG,     /*!< \brief Solution gradient communication for Green-Gauss (periodic only). */
  PERIODIC_PRIM_GG,    /*!< \brief Primitive gradient communication for Green-Gauss (periodic only). */
  PERIODIC_SOL_LS,     /*!< \brief Solution gradient communication for weighted Least Squares (periodic only). */
  PERIODIC_PRIM_LS,    /*!< \brief Primitive gradient communication for weighted Least Squares (periodic only). */
  PERIODIC_SOL_ULS,    /*!< \brief Solution gradient communication for unwieghted Least Squares (periodic only). */
  PERIODIC_PRIM_ULS,   /*!< \brief Primitive gradient communication for unweighted Least Squares (periodic only). */
  PERIODIC_SOL_GG_R,   /*!< \brief Same but reconstruction. */
  PERIODIC_PRIM_GG_R,  /*!< \brief Same but reconstruction. */
  PERIODIC_SOL_LS_R,   /*!< \brief Same but reconstruction. */
  PERIODIC_PRIM_LS_R,  /*!< \brief Same but reconstruction. */
  PERIODIC_SOL_ULS_R,  /*!< \brief Same but reconstruction. */
  PERIODIC_PRIM_ULS_R, /*!< \brief Same but reconstruction. */
  PERIODIC_LIM_SOL_1,  /*!< \brief Solution limiter communication phase 1 of 2 (periodic only). */
  PERIODIC_LIM_SOL_2,  /*!< \brief Solution limiter communication phase 2 of 2 (periodic only). */
  PERIODIC_LIM_PRIM_1, /*!< \brief Primitive limiter communication phase 1 of 2 (periodic only). */
  PERIODIC_LIM_PRIM_2, /*!< \brief Primitive limiter communication phase 2 of 2 (periodic only). */
  PERIODIC_IMPLICIT,   /*!< \brief Implicit update communication to ensure consistency across periodic boundaries. */
};

/*!
 * \brief Vertex-based quantities exchanged in MPI point-to-point communications.
 */
enum class MpiQuantities {
  SOLUTION,             /*!< \brief Conservative solution communication. */
  SOLUTION_OLD,         /*!< \brief Conservative solution old communication. */
  SOLUTION_GRADIENT,    /*!< \brief Conservative solution gradient communication. */
  SOLUTION_GRAD_REC,    /*!< \brief Conservative solution reconstruction gradient communication. */
  SOLUTION_LIMITER,     /*!< \brief Conservative solution limiter communication. */
  SOLUTION_GEOMETRY,    /*!< \brief Geometry solution communication. */
  PRIMITIVE_GRADIENT,   /*!< \brief Primitive gradient communication. */
  PRIMITIVE_GRAD_REC,   /*!< \brief Primitive reconstruction gradient communication. */
  PRIMITIVE_LIMITER,    /*!< \brief Primitive limiter communication. */
  UNDIVIDED_LAPLACIAN,  /*!< \brief Undivided Laplacian communication. */
  MAX_EIGENVALUE,       /*!< \brief Maximum eigenvalue communication. */
  SENSOR,               /*!< \brief Dissipation sensor communication. */
  AUXVAR_GRADIENT,      /*!< \brief Auxiliary variable gradient communication. */
  COORDINATES,          /*!< \brief Vertex coordinates communication. */
  COORDINATES_OLD,      /*!< \brief Old vertex coordinates communication. */
  MAX_LENGTH,           /*!< \brief Maximum length communication. */
  GRID_VELOCITY,        /*!< \brief Grid velocity communication. */
  SOLUTION_EDDY,        /*!< \brief Turbulent solution plus eddy viscosity communication. */
  STOCH_SOURCE_LANG,    /*!< \brief Stochastic source term for Langevin equations communication. */
  DES_LENGTHSCALE,      /*!< \brief DES length scale communication. */
  SOLUTION_MATRIX,      /*!< \brief Matrix solution communication. */
  SOLUTION_MATRIXTRANS, /*!< \brief Matrix transposed solution communication. */
  NEIGHBORS,            /*!< \brief Neighbor point count communication (for JST). */
  SOLUTION_FEA,         /*!< \brief FEA solution communication. */
  MESH_DISPLACEMENTS,   /*!< \brief Mesh displacements at the interface. */
  SOLUTION_TIME_N,      /*!< \brief Solution at time n. */
  SOLUTION_TIME_N1,     /*!< \brief Solution at time n-1. */
  MOM_COEFF,            /*!< \brief Momentum coefficient for the Rhie-Chow scheme. */
  MOM_CORRECTION,  /*!< \brief Momentum correction for the pressure-based poisson solver (used when computing HbyA). */
  HBYA_CORRECTION, /*!< \brief HbyA correction for the pressure-based poisson solver. */
};

/*!
 * \brief MPI communication level
 */
enum CommLevel {
  COMM_NONE = 0,    /*!< \brief Disable all MPI comms. Purely for testing, as results are incorrect. */
  COMM_MINIMAL = 1, /*!< \brief Perform only the minimal set of MPI communications for correctness. Disables many
                       console and output comms. */
  COMM_FULL = 2     /*!< \brief Perform all MPI communications. */
};
static const MapType<std::string, CommLevel> COMM_MAP = {MakePair("NONE", COMM_NONE) MakePair("MINIMAL", COMM_MINIMAL)
                                                             MakePair("FULL", COMM_FULL)};

/*!
 * \brief Types of filter kernels, initially intended for structural topology optimization applications
 */
enum class EnumFilterKernel {
  CONSTANT_WEIGHT, /*!< \brief Uniform weight. */
  CONICAL_WEIGHT,  /*!< \brief Linear decay with distance from center point [Bruns and Tortorelli, 2001]. */
  GAUSSIAN_WEIGHT, /*!< \brief Bell shape around center point [Bruns and Tortorelli, 2003]. */
  DILATE_MORPH,    /*!< \brief Continuous version of the dilate morphology operator [Sigmund 2007]. */
  ERODE_MORPH,     /*!< \brief Continuous version of the erode morphology operator [Sigmund 2007].*/
};
static const MapType<std::string, EnumFilterKernel> FILTER_KERNEL_MAP = {
    MakePair("CONSTANT", EnumFilterKernel::CONSTANT_WEIGHT) MakePair("CONICAL", EnumFilterKernel::CONICAL_WEIGHT)
        MakePair("GAUSSIAN", EnumFilterKernel::GAUSSIAN_WEIGHT) MakePair("DILATE", EnumFilterKernel::DILATE_MORPH)
            MakePair("ERODE", EnumFilterKernel::ERODE_MORPH)};

/*!
 * \brief Types of projection function, initially intended for structural topology optimization applications
 */
enum class EnumProjectionFunction {
  NONE,           /*!< \brief No projection. */
  HEAVISIDE_UP,   /*!< \brief Project values towards 1. */
  HEAVISIDE_DOWN, /*!< \brief Project values towards 0. */
};
static const MapType<std::string, EnumProjectionFunction> PROJECTION_FUNCTION_MAP = {
    MakePair("NO_PROJECTION", EnumProjectionFunction::NONE)
        MakePair("HEAVISIDE_UP", EnumProjectionFunction::HEAVISIDE_UP)
            MakePair("HEAVISIDE_DOWN", EnumProjectionFunction::HEAVISIDE_DOWN)};

/*!
 * \brief the different validation solution
 */
enum class VerificationSolution {
  NONE,                    /*!< \brief No verification solution, standard solver mode. */
  INVISCID_VORTEX,         /*!< \brief Inviscid vortex. Exact solution of the unsteady Euler equations. */
  RINGLEB,                 /*!< \brief Ringleb flow. Exact solution of the steady Euler equations. */
  NS_UNIT_QUAD,            /*!< \brief Exact solution of the laminar Navier Stokes equations without heat conduction. */
  TAYLOR_GREEN_VORTEX,     /*!< \brief Taylor Green Vortex. */
  INC_TAYLOR_GREEN_VORTEX, /*!< \brief Incompressible Taylor Green Vortex (2D). */
  MMS_NS_UNIT_QUAD,        /*!< \brief Manufactured solution of the laminar Navier Stokes equations on a unit quad. */
  MMS_NS_UNIT_QUAD_WALL_BC, /*!< \brief Manufactured solution of the laminar Navier Stokes equations on a unit quad with
                               wall BC's. */
  MMS_NS_TWO_HALF_CIRCLES,  /*!< \brief Manufactured solution of the laminar Navier Stokes equations between two half
                               circles. */
  MMS_NS_TWO_HALF_SPHERES,  /*!< \brief Manufactured solution of the laminar Navier Stokes equations between two half
                               spheres. */
  MMS_INC_EULER,            /*!< \brief Manufactured solution of the incompressible Euler equations. */
  MMS_INC_NS,               /*!< \brief Manufactured solution of the laminar incompressible Navier Stokes equations. */
  USER_DEFINED_SOLUTION,    /*!< \brief User defined solution. */
};
static const MapType<std::string, VerificationSolution> VERIFICATION_SOLUTION_MAP = {
    MakePair("NO_VERIFICATION_SOLUTION", VerificationSolution::NONE) MakePair(
        "INVISCID_VORTEX", VerificationSolution::INVISCID_VORTEX) MakePair("RINGLEB", VerificationSolution::RINGLEB)
        MakePair("NS_UNIT_QUAD", VerificationSolution::NS_UNIT_QUAD)
            MakePair("TAYLOR_GREEN_VORTEX", VerificationSolution::TAYLOR_GREEN_VORTEX)
                MakePair("INC_TAYLOR_GREEN_VORTEX", VerificationSolution::INC_TAYLOR_GREEN_VORTEX)
                    MakePair("MMS_NS_UNIT_QUAD", VerificationSolution::MMS_NS_UNIT_QUAD)
                        MakePair("MMS_NS_UNIT_QUAD_WALL_BC", VerificationSolution::MMS_NS_UNIT_QUAD_WALL_BC)
                            MakePair("MMS_NS_TWO_HALF_CIRCLES", VerificationSolution::MMS_NS_TWO_HALF_CIRCLES)
                                MakePair("MMS_NS_TWO_HALF_SPHERES", VerificationSolution::MMS_NS_TWO_HALF_SPHERES)
                                    MakePair("MMS_INC_EULER", VerificationSolution::MMS_INC_EULER)
                                        MakePair("MMS_INC_NS", VerificationSolution::MMS_INC_NS) MakePair(
                                            "USER_DEFINED_SOLUTION", VerificationSolution::USER_DEFINED_SOLUTION)};

/*!
 * \brief Types of streamwise periodicity.
 */
enum class EnumStreamwisePeriodic {
  NONE,          /*!< \brief No streamwise periodic flow. */
  PRESSURE_DROP, /*!< \brief Prescribed pressure drop. */
  MASSFLOW,      /*!< \brief Prescribed massflow. */
};
static const MapType<std::string, EnumStreamwisePeriodic> STREAMWISE_PERIODIC_MAP = {
    MakePair("NONE", EnumStreamwisePeriodic::NONE) MakePair("PRESSURE_DROP", EnumStreamwisePeriodic::PRESSURE_DROP)
        MakePair("MASSFLOW", EnumStreamwisePeriodic::MASSFLOW)};

/*!
 * \brief Container to hold Variables for streamwise Periodic flow as they are often used together in places.
 */
struct StreamwisePeriodicValues {
  su2double streamwisePeriodicPressureDrop; /*!< \brief Value of prescribed pressure drop [Pa] which results in an
                                               artificial body force vector. */
  su2double streamwisePeriodicMassFlow;     /*!< \brief Value of current massflow [kg/s] which results in a delta p and
                                               therefore an artificial body force vector. */
  su2double
      streamwisePeriodicIntegratedHeatFlow;     /*!< \brief Value of of the net sum of heatflow [W] into the domain. */
  su2double streamwisePeriodicInletTemperature; /*!< \brief Area avg static Temp [K] at the periodic inlet. Used for
                                                   adaptive outlet heatsink. */
  su2double streamwisePeriodicBoundaryArea;     /*!< \brief Global Surface area of the streamwise periodic interface. */
  su2double streamwisePeriodicAvgDensity;       /*!< \brief Area avg density on the periodic interface. */
};

/*!
 * \brief Type of POD basis generation (for use with libROM)
 */
enum class PodKind {
  STATIC,      /*!< \brief Use static SVD for POD basis generation. */
  INCREMENTAL, /*!< \brief Use incremental SVD for POD basis generation. */
};
static const MapType<std::string, PodKind> POD_MAP = {MakePair("STATIC_POD", PodKind::STATIC)
                                                          MakePair("INCREMENTAL_POD", PodKind::INCREMENTAL)};

/*!
 * \brief Type of operation for the linear system solver, changes the source of solver options.
 */
enum class LinearSolverMode {
  STANDARD,      /*!< \brief Operate in standard mode. */
  MESH_DEFORM,   /*!< \brief Operate in mesh deformation mode. */
  GRADIENT_MODE, /*!< \brief Operate in gradient smoothing mode. */
  POISSON,       /*!< \brief Operate in poisson solver mode. */
};

/*!
 * \brief mode of operation for the sobolev smoothing solver.
 */
enum class EnumSobolevModus {
  NONE,                 /*!< \brief Default option if none is choosen. */
  PARAM_LEVEL_COMPLETE, /*!< \brief Operate on parameter level. */
  MESH_LEVEL,           /*!< \brief Operate on mesh level. */
  ONLY_GRAD,            /*!< \brief Flag to only compute the original gradient. */
};
static const MapType<std::string, EnumSobolevModus> SOBOLEV_MODUS_MAP = {
    MakePair("NONE", EnumSobolevModus::NONE) MakePair("PARAM_LEVEL_COMPLETE", EnumSobolevModus::PARAM_LEVEL_COMPLETE)
        MakePair("MESH_LEVEL", EnumSobolevModus::MESH_LEVEL) MakePair("ONLY_GRADIENT", EnumSobolevModus::ONLY_GRAD)};

/*!
 * \brief Type of mesh deformation
 */
enum class DeformKind {
  ELASTIC, /*!< \brief Linear elasticity method. */
  RBF      /*!< \brief Radial basis function interpolation. */
};
static const MapType<std::string, DeformKind> DEFORM_KIND_MAP = {MakePair("ELASTIC", DeformKind::ELASTIC)
                                                                     MakePair("RBF", DeformKind::RBF)};

#undef MakePair
/* END_CONFIG_ENUMS */

class COptionBase {
 private:
  std::vector<std::string> value;

 public:
  virtual ~COptionBase() = default;

  const std::vector<std::string>& GetValue() const { return value; }

  virtual std::string SetValue(const std::vector<std::string>& val) {
    value = val;
    return "";
  }
  virtual void SetDefault() = 0;

  std::string OptionCheckMultipleValues(const std::vector<std::string>& optionValue, std::string typeId,
                                        const std::string& optionName) {
    if (optionValue.size() != 1) {
      std::string newString(optionName);
      newString.append(": multiple values for type ");
      newString.append(typeId);
      return newString;
    }
    return "";
  }

  std::string BadValue(std::string typeId, const std::string& optionName) {
    std::string newString(optionName);
    newString.append(": improper option value for type ");
    newString.append(typeId);
    return newString;
  }
};

#ifdef ENABLE_MAPS
#include "option_structure.inl"
#endif
