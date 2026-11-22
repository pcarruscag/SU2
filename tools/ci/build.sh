#!/bin/bash
# build.sh TREE CONFIG...: configures CONFIG of the CI build matrix with the flags of
# .github/workflows/regression.yml, builds and installs it, one configuration at a time.
#   TREE: a source tree made by make_src.sh, build_gc/ut/TREE_src. The build directory is
#         TREE_src/build_ci_CONFIG and the install build_ci/install/TREE/CONFIG.
#   Logs: build_ci/logs/TREE_CONFIG.{setup,build}.log. JOBS (default 10) sets the parallel jobs.
# Variants of a CONFIG: CONFIG-mpich (MPICH instead of Open MPI), CONFIG-strictfp (IEEE arithmetic, to tell
# code generation differences from logic differences) and CONFIG-nopy (without the Python wrapper).
R=$(cd "$(dirname "$0")/../.." && pwd)
export PATH=/usr/bin:$PATH  # system python (numpy, scipy, mpi4py), as in the CI containers
V=$1; shift
SRC=$R/build_gc/ut/${V}_src
[ -d "$SRC" ] || { echo "no source tree $SRC, see make_src.sh"; exit 1; }
ARCH="-Dcpu-arch=skylake"
declare -A F=(
 [BaseMPI]="-Denable-pywrapper=true -Denable-coolprop=true -Denable-mpp=true -Dinstall-mpp=true -Denable-mlpcpp=true -Denable-cantera=true -Denable-tests=true --warnlevel=2"
 [BaseMPI-nocantera]="-Denable-pywrapper=true -Denable-coolprop=true -Denable-mpp=true -Dinstall-mpp=true -Denable-mlpcpp=true -Denable-cantera=false -Denable-tests=true --warnlevel=2"
 [ReverseMPI]="-Denable-autodiff=true -Denable-normal=false -Denable-pywrapper=true -Denable-tests=true -Denable-mlpcpp=true --warnlevel=3"
 [ForwardMPI]="-Denable-directdiff=true -Denable-normal=false -Denable-tests=true -Denable-mlpcpp=true --warnlevel=3"
 [BaseNoMPI]="-Denable-pywrapper=true -Denable-openblas=true -Dwith-mpi=disabled -Denable-mlpcpp=true -Denable-tests=true --warnlevel=3"
 [ReverseNoMPI]="-Denable-autodiff=true -Denable-normal=false -Dwith-mpi=disabled -Denable-pywrapper=true -Denable-tests=true --warnlevel=3"
 [ForwardNoMPI]="-Denable-directdiff=true -Denable-normal=false -Dwith-mpi=disabled -Denable-tests=true --warnlevel=3"
 [ReverseTagNoMPI]="-Denable-autodiff=true -Denable-normal=false -Dwith-mpi=disabled -Denable-pywrapper=true -Denable-tests=true --warnlevel=3 -Dcodi-tape=Tag"
 [BaseOMP]="-Dwith-omp=true -Denable-mixedprec=true -Denable-pywrapper=true -Denable-tecio=false --warnlevel=3"
 [ReverseOMP]="-Denable-autodiff=true -Denable-normal=false -Dwith-omp=true -Denable-mixedprec=true -Denable-pywrapper=true -Denable-tecio=false --warnlevel=3"
 [ForwardOMP]="-Denable-directdiff=true -Denable-normal=false -Dwith-omp=true -Denable-mixedprec=true -Denable-pywrapper=true -Denable-tecio=false --warnlevel=3"
 [BaseNoMPI-asan]="--buildtype=debugoptimized -Denable-openblas=true -Dwith-mpi=disabled -Denable-mlpcpp=true --warnlevel=3 -Db_sanitize=address"
 [ReverseNoMPI-asan]="--buildtype=debugoptimized --optimization=1 -Denable-autodiff=true -Denable-normal=false -Dwith-mpi=disabled --warnlevel=3 -Db_sanitize=address"
)
mkdir -p "$R/build_ci/logs"
for c in "$@"; do
  B=$SRC/build_ci_$c; P=$R/build_ci/install/$V/$c; L=$R/build_ci/logs/${V}_$c
  FL=${F[${c%-mpich}]}; ENV=""
  # MPICH through its compiler wrappers (-Dcustom-mpi=true), because pkg-config "mpi" is Open MPI.
  [ "$c" != "${c%-mpich}" ] && { FL="$FL -Dcustom-mpi=true"; ENV="CC=mpicc.mpich CXX=mpicxx.mpich"; }
  [ "$c" != "${c%-strictfp}" ] && { FL=${F[${c%-strictfp}]}; ENV="CXX=$(dirname "$0")/gxx-strictfp"; }
  [ "$c" != "${c%-nopy}" ] && FL=$(echo ${F[${c%-nopy}]} | sed "s/-Denable-pywrapper=true//")
  [ -n "$FL" ] || { echo "$V $c UNKNOWN CONFIG"; continue; }
  # A previous install of Mutation++ makes the next configure fail (copytree of mpp-data), and with it the
  # regeneration of the build after any meson.build change, leaving a stale binary in the install.
  rm -rf "${P:?}/mpp-data"
  if [ ! -f $B/build.ninja ]; then
    (cd $R && env $ENV NINJA=$R/ninja python3 externals/meson/meson.py setup $B $SRC --prefix=$P $ARCH $FL) > $L.setup.log 2>&1 || { echo "$V $c SETUP FAILED"; continue; }
  fi
  # NINJA: meson has to find it when a meson.build changed and the build regenerates itself.
  NINJA=$R/ninja $R/ninja -j${JOBS:-10} -C $B install > $L.build.log 2>&1 && echo "$V $c OK" || echo "$V $c FAILED"
done
