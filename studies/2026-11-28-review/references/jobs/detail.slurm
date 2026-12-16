#!/bin/bash
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --constraint=avx2
#SBATCH -t 2:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/references/jobs/%x-%j.out
J=/home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/references/jobs; D=$J/detail
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1
CASES="o2_orca h2co_si hcfclbr_orca acetone_orca"
rm -rf $D/old $D/new
(cd /home/mcadmin/quchemreport_wt_59b5883 && xvfb-run -a python -W ignore $J/detail_run.py $D/old $CASES)
(cd /home/mcadmin/quchemreport_wt_93e7565 && xvfb-run -a python -W ignore $J/detail_run.py $D/new $CASES)
cd /home/mcadmin/quchemreport_wt_93e7565 && python -W ignore $J/detail_compare.py $D/old $D/new $CASES
echo "done on $(hostname)"
