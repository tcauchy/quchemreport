#!/bin/bash
# Audit point E4 (07/12/2026, Thomas Cauchy's approval): (1R,4R)-camphor test logs for CPL, g09 D.01 and ORCA 6.1
# usage: sbatch -J camphor-g09 regen_camphor.slurm gaussian/camphor
#        sbatch -J camphor-orca --nodes=1 --ntasks=4 --cpus-per-task=1 regen_camphor.slurm orca6/camphor
#        (ORCA runs 4 MPI processes: with 1 task of 4 cores Open MPI sees 1 slot and stops, 07/12/2026)
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --constraint=avx2
#SBATCH -t 24:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/references/jobs/%x-%j.out
# /usr/bin first: ORCA's MPI fails in MPI_Init when a conda MPICH shadows the system OpenMPI
export PATH=/usr/bin:$PATH
cd /home/mcadmin/quchemreport_qmckl_20261119
SECONDS=0; tests/data/regenerate.sh "$1"; echo "done in $SECONDS s on $(hostname)"
