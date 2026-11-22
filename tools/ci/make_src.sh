#!/bin/bash
# make_src.sh TREE [COMMIT]: creates or updates the source tree build_gc/ut/TREE_src that build.sh builds.
#   Without COMMIT: the tracked files of the working tree (new files must be added to git first). Run it
#   again after every change: unchanged files keep their timestamps, so only what changed is rebuilt, and
#   files deleted from git are deleted from the tree.
#   With COMMIT: the files of that commit (git archive), e.g. the merge base with upstream as a baseline.
# Copying the sources (instead of building the checkout) keeps the tested state fixed while work goes on.
# The tree is three levels below the repository: UnitTests/test_driver.cpp includes "../../../Common/...",
# which from a shallower tree would resolve to the checkout's Common instead of the tree's.
# The untracked files the build needs are linked or copied from the checkout: the submodules of externals/
# and subprojects/ (so their commits must match COMMIT's), ninja and su2preconfig.timestamp
# (run ./preconfigure.py in the checkout first).
set -e
R=$(cd "$(dirname "$0")/../.." && pwd)
V=${1:?TREE}; COMMIT=$2
T=$R/build_gc/ut/${V}_src
mkdir -p "$T"
cd "$R"
if [ -n "$COMMIT" ]; then
  git archive "$COMMIT" | tar -x -C "$T"
  git diff --quiet "$COMMIT" HEAD -- externals subprojects ||
    echo "warning: submodule commits differ between $COMMIT and HEAD, the tree uses HEAD's"
else
  git ls-files -z | grep -zv '^\(externals\|subprojects\)/' > "$T.files"
  rsync -a --from0 --files-from="$T.files" "$R/" "$T/"
  # Delete what is no longer tracked (except the build directories and the links made below).
  (cd "$T" && find . -type f -not -path './build_ci_*' -not -path './externals/*' -not -path './subprojects/*' \
     -printf '%P\0' | sort -z) > "$T.have"
  sort -z "$T.files" | comm -z -23 "$T.have" - | (cd "$T" && xargs -0 -r rm -f --)
  rm -f "$T.files" "$T.have"
  # The tracked files of externals/ and subprojects/, without the submodules (gitlinks, mode 160000).
  git ls-files -s externals subprojects | awk '$1 != "160000" {print $4}' | while read -r f; do
    mkdir -p "$T/$(dirname "$f")" && cp -a "$f" "$T/$f"
  done
fi
# Submodules (git archive writes them as empty directories) and subproject checkouts as links.
for d in $(git submodule status | awk '{print $2}') subprojects/cantera subprojects/CoolProp \
         subprojects/MLPCpp subprojects/Mutationpp; do
  [ -e "$R/$d" ] || continue
  [ -L "$T/$d" ] && continue
  rmdir "$T/$d" 2>/dev/null || true
  [ -e "$T/$d" ] && { echo "warning: $T/$d exists and is not empty, not linked"; continue; }
  ln -s "$R/$d" "$T/$d"
done
ln -sfn "$R/ninja" "$T/ninja"
cp -a "$R/su2preconfig.timestamp" "$T/"
echo "$T"
