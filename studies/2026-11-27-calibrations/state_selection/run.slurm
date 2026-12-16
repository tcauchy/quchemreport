#!/bin/bash
#SBATCH -J helic6
#SBATCH -o helic6-%j.out
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=10G
#SBATCH -t 6:00:00
# [6]helicene: optimization, 40 singlets, 20 triplets (calibration of the excited state selection, 27/11/2026)
cd /home/mcadmin/quchemreport_qmckl_20261119/validation/calculs_20261127/selection
export g09root=/applis; source /applis/g09/bsd/g09.profile; export GAUSS_SCRDIR=$PWD/scr
g09 < helicene6.inp > helicene6.log 2>&1
grep -c "Normal termination" helicene6.log
