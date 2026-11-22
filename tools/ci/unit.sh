#!/bin/bash
# unit.sh TREE CONFIG...: runs the unit test drivers like the CI unit_tests job, from a directory with the
# merged installs of the given configurations and the sources as src/SU2 (the tests read their data from
# src/SU2/UnitTests). Each driver runs as in CI, then again with a JUnit report to compare test cases.
R=$(cd "$(dirname "$0")/../.." && pwd)
export PATH=/usr/bin:$PATH
export PATH=$(echo "$PATH" | tr ':' '\n' | grep -vx "$R/build/bin" | paste -sd:)
export PYTHONPATH=$(echo "$PYTHONPATH" | tr ':' '\n' | grep -vx "$R/build/bin" | paste -sd:)
V=$1; shift
SRC=$R/build_gc/ut/${V}_src
W=$R/build_ci/unit/$V
rm -rf "${W:?}" && mkdir -p $W/install $W/src
for b in "$@"; do cp -a $R/build_ci/install/$V/$b/. $W/install/; done
ln -s $SRC $W/src/SU2

export OMPI_MCA_osc=pt2pt
export OMPI_MCA_btl_vader_single_copy_mechanism=none
export LD_LIBRARY_PATH=$W/install/lib
export CANTERA_DATA=$W/src/SU2/subprojects/cantera/data:$W/src/SU2/UnitTests/SU2_CFD/fluid
cd $W
for d in test_driver test_driver_AD test_driver_DD; do
  [ -x install/bin/$d ] || { echo "$V $d MISSING"; continue; }
  install/bin/$d > $d.log 2>&1; rc=$?
  install/bin/$d -r junit -o $d.xml > /dev/null 2>&1
  echo "$V $d exit=$rc $(grep -E '^(All tests passed|test cases:)' $d.log | tail -1)"
done
python3 src/SU2/UnitTests/SU2_CFD/output/check_nemo_convergence_migration.py $W/install/bin/test_driver > nemo.log 2>&1
echo "$V nemo_migration exit=$?"
