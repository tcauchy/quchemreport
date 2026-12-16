#!/bin/bash
# Point 1.1 (02/12/2026): cclib regression data for double hybrids (water B2PLYP-D3BJ/STO-3G, g09 D.01 and ORCA 6.1)
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --constraint=avx2
#SBATCH -t 0:20:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/references/jobs/%x-%j.out
export PATH=/usr/bin:$PATH
D=/home/mcadmin/cclib_pr_20261123/data
W=$(mktemp -d); cd $W
export g09root=/applis; set +e; source $g09root/g09/bsd/g09.profile; set -e; export GAUSS_SCRDIR=$W
cp $D/Gaussian/basicGaussian09/water_b2plyp_d3bj.com . && g09 < water_b2plyp_d3bj.com > water_b2plyp_d3bj.log
cp water_b2plyp_d3bj.log $D/Gaussian/basicGaussian09/
cp $D/ORCA/basicORCA6.1/water_b2plyp_d3bj.inp . && /applis/orca6.1/bin/orca water_b2plyp_d3bj.inp > water_b2plyp_d3bj.out 2>&1
cp water_b2plyp_d3bj.out $D/ORCA/basicORCA6.1/
grep -c "Normal termination" water_b2plyp_d3bj.log; grep -c "ORCA TERMINATED NORMALLY" water_b2plyp_d3bj.out
rm -rf $W
