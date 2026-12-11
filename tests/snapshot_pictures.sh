#!/bin/bash
# Reference pictures of the snapshot tests (portable mode, tests/snapshot.py), kept on the branch
# snapshot-pictures: ONE commit, replaced at each regeneration, so that the repository keeps only
# the current reference pictures, not every generation (Thomas Cauchy, 11/12/2026,
# validation/audits_20261206/point_tolerance/PLAN.md). files.json of each snapshot holds the sha256
# of its pictures: "check" says whether the pictures here are those of the snapshots.
#
#   tests/snapshot_pictures.sh fetch     get the branch from origin into tests/snapshot_pictures, then check
#   tests/snapshot_pictures.sh check     the pictures match files.json of tests/snapshots
#   tests/snapshot_pictures.sh commit    after tests/run_tests.sh --snapshots-regenerate: check, then make
#                                        the single commit of the branch (local); the push is printed,
#                                        not run (a force push, with the maintainer's approval)
#
# Without git (an extracted archive): download the branch archive from GitHub
# (.../archive/refs/heads/snapshot-pictures.tar.gz), extract its content into tests/snapshot_pictures,
# then run "check".
cd "$(dirname "$0")/.." || exit 1
PY=${QUCHEMREPORT_PYTHON:-/applis/conda_envs/quchemreport/bin/python}
DIR=tests/snapshot_pictures
check() { "$PY" -m tests.snapshot check-pictures; }
case "$1" in
fetch)
    git fetch origin snapshot-pictures || exit 1
    rm -rf "$DIR" && mkdir -p "$DIR" && git archive FETCH_HEAD | tar -x -C "$DIR" || exit 1
    check ;;
check)
    check ;;
commit)
    check || { echo "pictures do not match the snapshots: regenerate first"; exit 1; }
    head=$(git rev-parse --short HEAD)
    gitdir=$(git rev-parse --absolute-git-dir)
    index=$(mktemp) && rm -f "$index"      # a separate index: the index of the checkout is not touched
    (cd "$DIR" && GIT_INDEX_FILE=$index git --git-dir="$gitdir" --work-tree=. add -A .) || exit 1
    tree=$(GIT_INDEX_FILE=$index git --git-dir="$gitdir" write-tree) && rm -f "$index"
    commit=$(git commit-tree "$tree" -m "Reference pictures of the snapshots of $head (tests/snapshot_pictures.sh)") || exit 1
    git update-ref refs/heads/snapshot-pictures "$commit" || exit 1
    echo "branch snapshot-pictures = $(git rev-parse --short "$commit") (pictures of $head)"
    echo "to publish, with the maintainer's approval: git push --force origin snapshot-pictures" ;;
*)
    sed -n '2,18p' "$0"; exit 2 ;;
esac
