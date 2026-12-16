#!/bin/bash
#SBATCH -J orca_rot
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH -t 0:30:00
#SBATCH --constraint=avx2
#SBATCH -o orca-%j.out
cd "$SLURM_SUBMIT_DIR"; export PATH=/usr/bin:$PATH
/applis/orca6.1/bin/orca SPplus_rot90x.inp > SPplus_rot90x.out 2>&1; grep -c "ORCA TERMINATED NORMALLY" SPplus_rot90x.out
