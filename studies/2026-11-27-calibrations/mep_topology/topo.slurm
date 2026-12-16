#!/bin/bash
#SBATCH -J mep_topo
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=80G
#SBATCH -t 06:00:00
#SBATCH -o topo_%a-%j.out
# MEP topological prominence and equivalent extrema on the 150 calibration logs (27/11/2026)
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=4
export PYTHONPATH=/applis/cclib/lib/python3.12/site-packages
cd /home/mcadmin/quchemreport_qmckl_20261119/validation/calculs_20261127/mep_topology
/applis/conda_envs/quchemreport/bin/python -W ignore mep_topology.py $SLURM_ARRAY_TASK_ID 3
