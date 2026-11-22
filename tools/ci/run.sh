#!/bin/bash
# run.sh TREE NAME SCRIPT "ARGS" CONFIG...: runs one regression script like the CI test container
# (Docker-Builds/test/runTests.sh), in a fresh copy of the test data, with the installs of the given
# configurations (build.sh TREE CONFIG) merged into one install/, as the CI does with its artifacts.
#   DATA: test data directory made by make_data.sh (default build_ci/data). The script and its
#         test_vals are taken from DATA/TestCases, not from the source tree.
#   MPI=mpich: use the MPICH builds (CONFIG-mpich) and MPICH's mpirun.
# Writes build_ci/tests/TREE/NAME/log.txt and prints the number of passed and failed tests.
R=$(cd "$(dirname "$0")/../.." && pwd)
mkdir -p "$R/build_ci/pybin" && ln -sf /usr/bin/python3 "$R/build_ci/pybin/python"
export PATH=$R/build_ci/pybin:/usr/bin:$PATH  # system python also as "python", as in the CI containers
# Without an SU2 build from the shell profile: a binary missing from the test install must not be found there.
export PATH=$(echo "$PATH" | tr ':' '\n' | grep -vx "$R/build/bin" | paste -sd:)
export PYTHONPATH=$(echo "$PYTHONPATH" | tr ':' '\n' | grep -vx "$R/build/bin" | paste -sd:)
V=$1; NAME=$2; SCRIPT=$3; ARGS=$4; shift 4
if [ "$MPI" = mpich ]; then
  mkdir -p "$R/build_ci/mpichbin"
  for b in mpirun mpiexec; do ln -sf /usr/bin/$b.mpich "$R/build_ci/mpichbin/$b"; done
  for b in hydra_pmi_proxy hydra_nameserver hydra_persist; do ln -sf /usr/bin/$b "$R/build_ci/mpichbin/$b"; done
  export PATH=$R/build_ci/mpichbin:$PATH
fi
W=$R/build_ci/tests/$V/$NAME
rm -rf "${W:?}" && mkdir -p $W/install
for b in "$@"; do
  [ -d $R/build_ci/install/$V/$b ] || { echo "$V $NAME: no install of $b"; exit 1; }
  cp -a $R/build_ci/install/$V/$b/. $W/install/
done
D=${DATA:-$R/build_ci/data}
cp -aH $D/TestCases $D/Tutorials $W/

export SU2_RUN=$W/install/bin
export PATH=$SU2_RUN:$PATH
export PYTHONPATH=$SU2_RUN:$PYTHONPATH
export MPP_DATA_DIRECTORY=$SU2_RUN/../mpp-data
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:$SU2_RUN/../lib
export OMPI_MCA_btl_vader_single_copy_mechanism=none
export OMPI_MCA_osc=^ucx  # the UCX one-sided component of Open MPI fails on some machines
export OMPI_MCA_rmaps_base_oversubscribe=1

cd $W/TestCases
python3 $SCRIPT $ARGS > $W/log.txt 2>&1
rc=$?
echo "$V $NAME exit=$rc passed=$(grep -c '^ *passed - ' $W/log.txt) failed=$(grep -c '^\* FAILED - ' $W/log.txt)"
