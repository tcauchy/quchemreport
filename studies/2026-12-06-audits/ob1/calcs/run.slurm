#!/bin/bash
# Known error OB1 (15/12/2026): Gaussian 09 single points of H2O at charges +3 and -3 (doublets), B3LYP/6-31G*
# as tests/data/gaussian/h2o/H2O_SPplus.log, at the last geometry of H2O_OPT.log, for the failing-then-passing test.
# usage: sbatch run.slurm   (from this folder)
#SBATCH -J ob1-calc
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH -t 0:30:00
#SBATCH -o %x-%j.out
D=$SLURM_SUBMIT_DIR
W=$(mktemp -d /tmp/ob1_XXXXXX); cp "$D"/*.inp "$W"/
export g09root=/applis; source $g09root/g09/bsd/g09.profile; export GAUSS_SCRDIR=$W
echo "node $(hostname), work $W"
for job in H2O_SP3plus H2O_SP3minus; do
    (cd "$W" && g09 "$job.inp" < /dev/null)
    cp "$W/$job.log" "$D/"
    grep -q "Normal termination" "$D/$job.log" && echo "$job ok" || echo "WARNING: $job did not end normally"
done
rm -rf "$W"
