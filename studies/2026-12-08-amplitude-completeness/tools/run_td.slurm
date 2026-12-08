#!/bin/bash
# Point 2b, part 2: TD_default (inputs of tests/data / the isovalue study, unchanged) and TD_all
# (the same with every amplitude printed: ORCA tprint 1e-6, Gaussian IOp(9/40=4)) from the same
# start (same xyz / OPT.chk), so that both logs have the same orbitals.
# usage: sbatch --array=0-7 run.slurm
#SBATCH -J p2b-td
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --mem=14G
#SBATCH --constraint=avx2
#SBATCH -t 24:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/point_2b/runs/%x-%A_%a.out
CASES=(o2_orca h2co_orca acetone_orca camphor_orca o2_g09 pushpull_n1 pushpull_n6 ferrocene)
C=${CASES[$SLURM_ARRAY_TASK_ID]}
D=/home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/point_2b/runs/$C
W=$(mktemp -d /tmp/p2b_XXXXXX); cp "$D"/* "$W"/
echo "$C on $(hostname), work $W"; SECONDS=0
case $C in
  *_orca)
    # ORCA calls mpirun from the PATH: the system OpenMPI must come before any conda MPICH
    export PATH=/usr/bin:$PATH LD_LIBRARY_PATH=/applis/orca6.1/lib:$LD_LIBRARY_PATH
    for job in TD_default TD_all; do
        (cd "$W" && /applis/orca6.1/bin/orca $job.inp > $job.out 2>&1 < /dev/null)
        cp "$W/$job.out" "$D/"
        grep -q "ORCA TERMINATED NORMALLY" "$D/$job.out" && echo "$job ok ($SECONDS s)" || echo "WARNING: $job did not end normally"
    done ;;
  *)
    export g09root=/applis; source $g09root/g09/bsd/g09.profile; export GAUSS_SCRDIR=$W
    for job in TD_default TD_all; do
        cp "$W/OPT.chk" "$W/$job.chk"
        (cd "$W" && g09 $job.inp < /dev/null)
        cp "$W/$job.log" "$D/"
        grep -q "Normal termination" "$D/$job.log" && echo "$job ok ($SECONDS s)" || echo "WARNING: $job did not end normally"
    done ;;
esac
rm -rf "$W"; echo "done in $SECONDS s"
