#!/bin/bash
# Point TDA/ORCA (14/12/2026, approved by Thomas Cauchy): reference runs with every amplitude printed.
# ORCA 7.0 TDA tprint 1e-10 (|c| down to ~1e-5); Gaussian 09 TDA / TD IOp(9/40=5) (|c| > 1e-5).
# usage: sbatch --array=0-8 run.slurm
#SBATCH -J tda-ref
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --mem=16G
#SBATCH --constraint=avx2
#SBATCH -t 24:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_tda/runs/%x-%A_%a.out
CASES=(h2co_orca acetone_orca camphor_orca o2_orca pushpull_n6_orca h2co_g09_tda acetone_g09_tda pushpull_n6_g09_tda pushpull_n6_g09_td)
C=${CASES[$SLURM_ARRAY_TASK_ID]}
D=/home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_tda/runs/$C
W=$(mktemp -d /tmp/tda_XXXXXX); cp "$D"/* "$W"/
echo "$C on $(hostname), work $W"; SECONDS=0
case $C in
  *_orca)
    # ORCA calls mpirun from the PATH: the system OpenMPI must come before any conda MPICH
    export PATH=/usr/bin:$PATH LD_LIBRARY_PATH=/applis/orca7.0/lib:/applis/orca7.0:${LD_LIBRARY_PATH:-}
    (cd "$W" && /applis/orca7.0/orca TD_ref.inp > TD_ref.out 2>&1 < /dev/null)
    cp "$W/TD_ref.out" "$D/"
    grep -q "ORCA TERMINATED NORMALLY" "$D/TD_ref.out" && echo "ok ($SECONDS s)" || echo "WARNING: did not end normally" ;;
  *)
    export g09root=/applis; source $g09root/g09/bsd/g09.profile; export GAUSS_SCRDIR=$W
    [ -f "$W/OPT.chk" ] && cp "$W/OPT.chk" "$W/TD_ref.chk"
    (cd "$W" && g09 TD_ref.inp < /dev/null)
    cp "$W/TD_ref.log" "$D/"
    grep -q "Normal termination" "$D/TD_ref.log" && echo "ok ($SECONDS s)" || echo "WARNING: did not end normally" ;;
esac
rm -rf "$W"; echo "done in $SECONDS s"
