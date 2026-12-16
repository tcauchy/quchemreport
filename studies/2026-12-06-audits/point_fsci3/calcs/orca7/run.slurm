#!/bin/bash
# F-SCI-3 (14/12/2026): does ORCA 7.0 print the signed X/Y coefficients with tda false (6.1 prints weights only)?
#SBATCH -J fsci3-orca7
#SBATCH -p general
#SBATCH -n4
#SBATCH --mem=12G
#SBATCH --constraint=avx2
#SBATCH -t 1:00:00
#SBATCH -o %x-%j.out
D=$SLURM_SUBMIT_DIR; W=$(mktemp -d /tmp/fsci3o7_XXXXXX); export PATH=/usr/bin:$PATH
cp $D/camphor_TD_full.inp $D/camphor.xyz $W/; cd $W
LD_LIBRARY_PATH=/applis/orca7.0/lib:/applis/orca7.0:${LD_LIBRARY_PATH:-} /applis/orca7.0/orca camphor_TD_full.inp > camphor_TD_full.out 2>&1 < /dev/null
cp camphor_TD_full.out $D/; grep -q "ORCA TERMINATED NORMALLY" $D/camphor_TD_full.out && echo ok || echo WARNING; rm -rf $W
