#!/bin/bash
#SBATCH -J orca7cmp
#SBATCH -o %x-%j.out
#SBATCH -e %x-%j.err
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --mem=16G
#SBATCH --constraint=avx2
#SBATCH -t 10:00:00
# ORCA 6.1 vs 7.0 on the same inputs, same node, same 4 MPI processes (12/12/2026).
# Usage: sbatch series.slurm <molecule> <job> [<job>...]   (folders <molecule>/v61 and v70)
# Each job runs with 6.1 then with 7.0 before the next job, so that both versions see the same
# load of the node; the jobs of a series run one after the other (the later ones read
# OPT_FREQ.xyz / OPT_ET1.xyz written by the earlier ones).
set -u
W=/home/mcadmin/quchemreport_qmckl_20261119/validation/orca7_20261212
mol=$1; shift
# ORCA calls "mpirun" from the PATH: the system OpenMPI must come before any conda MPICH
export PATH=/usr/bin:$PATH
echo "node $(hostname), start $(date +%F' '%T)"

run() {  # run <version dir> <orca executable> <lib dir> <job>
    local dir=$W/$mol/$1 exe=$2 lib=$3 job=$4 t0 t1
    cd "$dir" || return 1
    t0=$(date +%s)
    LD_LIBRARY_PATH=$lib:${LD_LIBRARY_PATH:-} "$exe" "$job.inp" > "$job.out" 2>&1
    t1=$(date +%s)
    if grep -q "ORCA TERMINATED NORMALLY" "$job.out"; then s=OK; else s=FAILED; fi
    printf '%s\t%s\t%s\t%s\t%d\n' "$mol" "$job" "$1" "$s" $((t1 - t0)) | tee -a "$W/timings.tsv"
    [ "$s" = OK ]
}

for job in "$@"; do
    run v61 /applis/orca6.1/bin/orca /applis/orca6.1/lib "$job"; r61=$?
    run v70 /applis/orca7.0/orca /applis/orca7.0/lib:/applis/orca7.0 "$job"; r70=$?
    if [ $r61 -ne 0 ] || [ $r70 -ne 0 ]; then echo "stop after $job"; exit 1; fi
done
echo "done $(date +%F' '%T)"
