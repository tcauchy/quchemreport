#!/bin/bash
# Point "solvent" (04/12/2026), commit 1: single points of h2co (neutral, cation, anion) in water at the
# ground-state optimized geometry, g09 D.01 SMD and ORCA 6.1 CPCM, same keywords as the gas-phase SP+ / SP-
# except the solvent. The parent jobs (Gaussian OPT for its checkpoint, ORCA OPT_FREQ for its xyz file) are
# rerun in a temporary folder, as tests/data/regenerate.sh would; only the new solvent logs are copied into
# tests/data. The reruns are kept here, to check that they give the geometry of the committed logs (same
# coordinates AND orientation: the Fukui grids need both).
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --constraint=avx2
#SBATCH -t 2:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/point_solvent/%x-%j.out
export PATH=/usr/bin:$PATH
D=/home/mcadmin/quchemreport_qmckl_20261119/tests/data
J=/home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/point_solvent
SECONDS=0
# Gaussian
w=$(mktemp -d); cp $D/gaussian/h2co/*.inp $w/
export g09root=/applis; set +e; source $g09root/g09/bsd/g09.profile; export GAUSS_SCRDIR=$w
for pair in "OPT" "SP_SMD OPT" "SPplus_SMD OPT" "SPminus_SMD OPT"; do
    set -- $pair; job=$1; from=$2
    [ -n "$from" ] && cp $w/$from.chk $w/$job.chk
    (cd $w && g09 $job.inp)
    grep -q "Normal termination" $w/$job.log || echo "WARNING: gaussian $job did not end normally"
    echo "gaussian $job done at $SECONDS s"
done
mkdir -p $J/rerun_gaussian; cp $w/*.log $J/rerun_gaussian/
for job in SP_SMD SPplus_SMD SPminus_SMD; do gzip -9nc $w/$job.log > $D/gaussian/h2co/$job.log.gz; done
rm -rf $w
# ORCA
w=$(mktemp -d); cp $D/orca6/h2co/*.inp $w/
for job in OPT_FREQ SP_CPCM SPplus_CPCM SPminus_CPCM; do
    (cd $w && /applis/orca6.1/bin/orca $job.inp > $job.out 2>&1)
    grep -q "ORCA TERMINATED NORMALLY" $w/$job.out || echo "WARNING: orca $job did not end normally"
    echo "orca $job done at $SECONDS s"
done
mkdir -p $J/rerun_orca; cp $w/*.out $w/*.xyz $J/rerun_orca/
for job in SP_CPCM SPplus_CPCM SPminus_CPCM; do gzip -9nc $w/$job.out > $D/orca6/h2co/$job.out.gz; done
rm -rf $w
echo "done in $SECONDS s on $(hostname)"
