#!/bin/bash
# Point 1.1 (02/12/2026): test logs of post-SCF methods (MP2, double hybrids, CCSD(T)), g09 D.01 and ORCA 6.1
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --constraint=avx2
#SBATCH -t 1:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/references/jobs/%x-%j.out
export PATH=/usr/bin:$PATH
cd /home/mcadmin/quchemreport_qmckl_20261119
SECONDS=0; tests/data/regenerate.sh gaussian/postscf orca6/postscf; echo "done in $SECONDS s on $(hostname)"
