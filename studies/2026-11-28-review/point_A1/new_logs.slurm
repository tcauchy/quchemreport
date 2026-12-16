#!/bin/bash
# Point A1 (06/12/2026), commit 1: the new test logs (gaussian/solvent SP_Onsager, gaussian/dispersion APFD,
# orca6/solvent SP_COSMORS and SP_DDCOSMO) run with tests/data/regenerate.sh in a separate tree holding only the
# new jobs, so that the committed logs of these folders are not rerun.
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --constraint=avx2
#SBATCH -t 1:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/point_A1/%x-%j.out
export PATH=/usr/bin:$PATH
cd /home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/point_A1/new_logs
./regenerate.sh gaussian/solvent gaussian/dispersion orca6/solvent
echo "done on $(hostname)"
