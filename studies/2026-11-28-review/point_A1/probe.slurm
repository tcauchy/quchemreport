#!/bin/bash
# Point A1 (06/12/2026): water single points with each solvent model and dispersion variant of g09 D.01
# and ORCA 6.1, to see which ones cclib (/applis/cclib 8cdeef63) does not read and what quchemreport
# 8bcdb51 then shows. Inputs in inputs/, outputs in outputs/ (kept, small).
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --constraint=avx2
#SBATCH -t 1:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/point_A1/%x-%j.out
export PATH=/usr/bin:$PATH
J=/home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/point_A1
mkdir -p $J/outputs; SECONDS=0
w=$(mktemp -d); cp $J/inputs/gaussian/*.inp $J/inputs/orca/*.inp $w/
export g09root=/applis; set +e; source $g09root/g09/bsd/g09.profile; export GAUSS_SCRDIR=$w
for f in $J/inputs/gaussian/*.inp; do job=$(basename $f .inp); (cd $w && timeout 600 g09 $job.inp); echo "gaussian $job at $SECONDS s"; done
for f in $J/inputs/orca/*.inp; do job=$(basename $f .inp); (cd $w && timeout 600 /applis/orca6.1/bin/orca $job.inp > $job.out 2>&1); echo "orca $job at $SECONDS s"; done
cp $w/*.log $w/*.out $J/outputs/; rm -rf $w
cd /applis/quchemreport
PYTHONDONTWRITEBYTECODE=1 /applis/conda_envs/quchemreport/bin/python -W ignore $J/probe_outputs.py $J/outputs 2>&1 | grep -v pkg_resources
echo "done in $SECONDS s on $(hostname)"
