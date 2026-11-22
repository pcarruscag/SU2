#!/bin/bash
# make_data.sh NAME TREE TESTCASES_REF TUTORIALS_REF: creates the test data build_ci/NAME for run.sh (DATA=...),
# as the CI test container assembles it:
#   TestCases: TestCases/ of the source tree TREE (scripts and test_vals), with the files of the TestCases
#              repository at TESTCASES_REF copied on top (meshes, restarts, reference files).
#   Tutorials: the Tutorials repository at TUTORIALS_REF.
# The repositories are expected next to this one (../SU2_TestCases, ../Tutorials), or set TESTCASES_REPO
# and TUTORIALS_REPO. Regenerate after changing test_vals or the data branches: run.sh reads the scripts
# from the data, not from the source tree.
set -e
R=$(cd "$(dirname "$0")/../.." && pwd)
NAME=${1:?NAME}; TREE=${2:?TREE}; TC_REF=${3:?TESTCASES_REF}; TUT_REF=${4:?TUTORIALS_REF}
TC=${TESTCASES_REPO:-$R/../SU2_TestCases}; TUT=${TUTORIALS_REPO:-$R/../Tutorials}
D=$R/build_ci/$NAME
rm -rf "${D:?}" && mkdir -p "$D/Tutorials"
cp -a "$R/build_gc/ut/${TREE}_src/TestCases" "$D/"
git -C "$TC" archive "$TC_REF" | tar -x -C "$D/TestCases"
git -C "$TUT" archive "$TUT_REF" | tar -x -C "$D/Tutorials"
echo "$D: TestCases of $TREE + $TC_REF, Tutorials $TUT_REF"
