#!/bin/bash
#SBATCH -J moist
#SBATCH -o %x-%j.out
#SBATCH -e %x-%j.err
#SBATCH --partition=general
#SBATCH --ntasks=4
#SBATCH --mem=8G
#SBATCH --constraint=avx2
#SBATCH -t 01:00:00
# ORCA 7.0 MOIST solvation test (12/12/2026): what do cclib and QuChemReport read?
cd /home/mcadmin/quchemreport_qmckl_20261119/validation/orca7_20261212/moist
export PATH=/usr/bin:$PATH
export LD_LIBRARY_PATH=/applis/orca7.0/lib:/applis/orca7.0:${LD_LIBRARY_PATH:-}
for j in gas cpcm_native moist_cpcm_svdw moist_iefpcm_solvent moist_block; do
    /applis/orca7.0/orca $j.inp > $j.out 2>&1
    grep -q "ORCA TERMINATED NORMALLY" $j.out && echo "$j OK" || echo "$j FAILED"
done
