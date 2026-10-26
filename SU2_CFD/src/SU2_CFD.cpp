/*!
 * \file SU2_CFD.cpp
 * \brief Main file of the SU2 Computational Fluid Dynamics code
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

#include "../include/SU2_CFD.hpp"
#include "../../Common/include/tracy_structure.hpp"
#include "Eigen/src/Core/products/Parallelizer.h"

/* Include file, needed for the runtime NaN catching. You also have to include feenableexcept(...) below. */
//#include <fenv.h>

using namespace std;

int main(int argc, char *argv[]) {

  char configFileName[MAX_STRING_SIZE];
  bool dryRun = false;
  int numThreads = omp_get_max_threads();
  bool useThreadMult = false;
  std::string filename = "default.cfg";

  /*--- Command line parsing ---*/

  CLI::App app{"SU2 v8.5.0 \"Harrier\", The Open-Source CFD Code"};
  app.add_flag("-d,--dryrun", dryRun, "Enable dry run mode.\n"
                                       "Only execute preprocessing steps using a dummy geometry.");
  app.add_option("-t,--threads", numThreads, "Number of OpenMP threads per MPI rank.");
  app.add_flag("--thread_multiple", useThreadMult, "Request MPI_THREAD_MULTIPLE thread support.");
  app.add_option("configfile", filename, "A config file.")->check(CLI::ExistingFile);

  CLI11_PARSE(app, argc, argv)

  /*--- OpenMP setup ---*/

  omp_set_num_threads(numThreads);
  Eigen::setNbThreads(1);

  /*--- MPI initialization, and buffer setting ---*/

#if defined(HAVE_OMP) && defined(HAVE_MPI)
  int required = useThreadMult? MPI_THREAD_MULTIPLE : MPI_THREAD_FUNNELED;
  int provided;
  SU2_MPI::InitThread(&argc, &argv, required, &provided);
#else
  SU2_MPI::Init(&argc, &argv);
#endif
  SU2_MPI::Comm mpiCommunicator = SU2_MPI::GetComm();

  /*--- Further initializations are placed in the constructor of CDriverBase, to ensure that they are also seen by the
   python wrapper. */

  /*--- Uncomment the following line if runtime NaN catching is desired. ---*/
  // feenableexcept(FE_INVALID | FE_OVERFLOW | FE_DIVBYZERO );

  /*--- Create a pointer to the main SU2 Driver ---*/

  CDriver* driver = nullptr;

  /*--- Load in the number of zones and spatial dimensions in the mesh file (If no config
   file is specified, default.cfg is used) ---*/
  strcpy(configFileName, filename.c_str());

  /*--- Read the name and format of the input mesh file to get from the mesh
   file the number of zones and dimensions from the numerical grid (required
   for variables allocation). ---*/

  const CConfig config(configFileName, Su2Component::SU2_CFD);
  const unsigned short nZone = config.GetnZone();

  /*--- First, given the basic information about the number of zones and the
   solver types from the config, instantiate the appropriate driver for the problem
   and perform all the preprocessing. ---*/

  const bool discAdj = config.GetDiscreteAdjoint();
  const bool multizone = config.GetMultizoneProblem();
  const bool harmonicBalance = (config.GetTimeMarching() == TimeMarching::HARMONIC_BALANCE);

  BEGIN_SU2_ZONE_N("Preprocessing")
  if (dryRun) {

    /*--- Dry Run. ---*/
    driver = new CDummyDriver(configFileName, nZone, mpiCommunicator);

  }
  else if (!multizone && !harmonicBalance) {

    /*--- Generic single zone problem: instantiate the single zone driver class. ---*/
    if (nZone != 1)
      SU2_MPI::Error("The required solver doesn't support multizone simulations", CURRENT_FUNCTION);

    if (discAdj) {
      driver = new CDiscAdjSinglezoneDriver(configFileName, nZone, mpiCommunicator);
    }
    else {
      driver = new CSinglezoneDriver(configFileName, nZone, mpiCommunicator);
    }

  }
  else if (multizone) {

    /*--- Generic multizone problems. ---*/
    if (discAdj) {
      driver = new CDiscAdjMultizoneDriver(configFileName, nZone, mpiCommunicator);
    }
    else {
      driver = new CMultizoneDriver(configFileName, nZone, mpiCommunicator);
    }

  }
  else {
    assert(harmonicBalance);

    /*--- Harmonic balance problem: instantiate the Harmonic Balance driver class. ---*/
    driver = new CHBDriver(configFileName, nZone, mpiCommunicator);

  }
  END_SU2_ZONE

  /*--- Launch the main external loop of the solver. ---*/

  driver->StartSolver();

  /*--- Finalize solver, delete all the containers, close history file, exit SU2. ---*/

  driver->Finalize();

  delete driver;

  /*--- Finalize AD. ---*/
  AD::Finalize();

  /*--- Finalize MPI parallelization. ---*/
  SU2_MPI::Finalize();

  /*--- Finalize OpenMP. ---*/
  omp_finalize();

  return EXIT_SUCCESS;

}
