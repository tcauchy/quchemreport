#!/bin/bash
# openCOSMO-RS with ORCA 7.0 (14/12/2026): format of the coordinate blocks for the cclib fix (orca6 input as is)
#SBATCH -J cosmors7
#SBATCH -p general
#SBATCH -n1
#SBATCH --mem=8G
#SBATCH --constraint=avx2
#SBATCH -t 1:00:00
#SBATCH -o %x-%j.out
export PATH=/usr/bin:$PATH LD_LIBRARY_PATH=/applis/orca7.0/lib:/applis/orca7.0:${LD_LIBRARY_PATH:-}
W=$(mktemp -d /tmp/cosmors7_XXXXXX); cp $SLURM_SUBMIT_DIR/SP_COSMORS.inp $W/; cd $W
/applis/orca7.0/orca SP_COSMORS.inp > SP_COSMORS.out 2>&1 < /dev/null; cp SP_COSMORS.out $SLURM_SUBMIT_DIR/
grep -q "ORCA TERMINATED NORMALLY" SP_COSMORS.out && echo ok || echo WARNING; rm -rf $W
