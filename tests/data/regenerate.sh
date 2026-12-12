#!/bin/bash
# Regenerates the compressed logs of tests/data from their inputs.
#
#   tests/data/regenerate.sh gaussian/h2co orca6/functionals ...
#
# Each folder has a jobs.txt file: one job per line, in order, with for Gaussian
# the optional job whose checkpoint is copied first ("FREQ OPT": FREQ starts from OPT.chk);
# for ORCA, a second column only says which geometry the input reads (xyzfile).
# The jobs run in a temporary folder; only the gzipped logs are copied back.
# Programs: Gaussian 09 (g09root, default /applis) and ORCA: the folders orca6/ with ORCA 6.1
# (ORCA_BIN, default /applis/orca6.1/bin/orca), orca7/ with ORCA 7.0 (ORCA7_BIN, default
# /applis/orca7.0/orca, whose libraries are in the same folder). gaussian/h2o comes from examples/
# and orca5/ from ORCA 5.0.4: they have no jobs.txt and are not regenerated.
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
ORCA_BIN=${ORCA_BIN:-/applis/orca6.1/bin/orca}
ORCA7_BIN=${ORCA7_BIN:-/applis/orca7.0/orca}
export g09root=${g09root:-/applis}

for dir in "$@"; do
    src="$HERE/$dir"
    [ -f "$src/jobs.txt" ] || { echo "$dir: no jobs.txt, skipped"; continue; }
    work=$(mktemp -d)
    cp "$src"/*.inp "$work"/
    ls "$src"/*.xyz > /dev/null 2>&1 && cp "$src"/*.xyz "$work"/
    case $dir in
        gaussian/*)
            set +e   # g09.profile ends with a non-zero status
            source "$g09root/g09/bsd/g09.profile"
            set -e
            export GAUSS_SCRDIR=$work
            grep -v '^#' "$src/jobs.txt" | while read -r job from; do
                [ -n "$from" ] && cp "$work/$from.chk" "$work/$job.chk"
                (cd "$work" && g09 "$job.inp")
                grep -q "Normal termination" "$work/$job.log" || echo "WARNING: $dir/$job did not end normally"
                gzip -9nc "$work/$job.log" > "$src/$job.log.gz"
            done ;;
        orca*)
            orca=$ORCA_BIN
            if [[ $dir == orca7/* ]]; then
                orca=$ORCA7_BIN
                export LD_LIBRARY_PATH=$(dirname "$ORCA7_BIN"):${LD_LIBRARY_PATH:-}
            fi
            # the second column (geometry to start from, e.g. "OPT_ES1 OPT_FREQ") is information only:
            # the ORCA input reads that geometry itself (* xyzfile ... OPT_FREQ.xyz, same folder)
            grep -v '^#' "$src/jobs.txt" | while read -r job _; do
                # stdin from /dev/null: with %pal, ORCA starts mpirun, which reads stdin and would
                # swallow the remaining lines of jobs.txt (07/12/2026: only OPT_FREQ of camphor ran)
                (cd "$work" && "$orca" "$job.inp" > "$job.out" 2>&1 < /dev/null) || true
                grep -q "ORCA TERMINATED NORMALLY" "$work/$job.out" || echo "WARNING: $dir/$job did not end normally"
                gzip -9nc "$work/$job.out" > "$src/$job.out.gz"
            done ;;
    esac
    rm -rf "$work"
    echo "$dir: done"
done
