#!/bin/bash
#SBATCH -J tdip
#SBATCH -o tdip-%j.out
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=8G
#SBATCH -t 2:00:00
# TD with all amplitudes printed (IOp(9/40=4)): check of the transition dipoles and overlap densities (27/11/2026)
cd /home/mcadmin/quchemreport_qmckl_20261119/validation/calculs_20261127/tdip
export g09root=/applis; source /applis/g09/bsd/g09.profile; export GAUSS_SCRDIR=$PWD/scr
for m in acetone hcfclbr; do g09 < ${m}_TDfull.inp > ${m}_TDfull.log 2>&1 & done; wait
grep -c "Normal termination" *_TDfull.log
