#!/bin/bash
# F-SCI-3 commit 5 (15/12/2026): does a report accept two td logs of the same geometry, ORCA camphor TDA
# (tests/data orca6/camphor/TD.out) + full TD-DFT (../calcs/orca6/camphor_TD_full.out, tda false, same
# geometry)? Case camphor_orca of tests/snapshot.py + the second td log. usage: sbatch run.slurm WORKTREE
#SBATCH -J fsci3-twotd
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --constraint=avx2
#SBATCH -t 1:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_fsci3/two_td/%x-%j.out
P=/home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_fsci3/two_td
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
C=$1; R=$P/run_$SLURM_JOB_ID; mkdir -p $R
echo "checkout $(git -C $C rev-parse --short HEAD) on $(hostname)"
(cd $C && PYTHONPATH=$C:/applis/cclib/lib/python3.12/site-packages python -c "
import os, shutil, yaml
from tests import snapshot
cfg = snapshot.case_config('camphor_orca')
tmp = os.path.dirname(os.path.dirname(os.path.dirname(cfg['logfiles'][0]['path'])))
shutil.copytree(tmp, '$R/data')
for e in cfg['logfiles']:
    e['path'] = e['path'].replace(tmp, '$R/data', 1)
cfg['logfiles'].insert(2, {'path': '$P/../calcs/orca6/camphor_TD_full.out', 'type': 'td'})
cfg['output']['output_path'] = '$R/output'
yaml.safe_dump(cfg, open('$R/report.yaml', 'w'), sort_keys=False)")
cd $R && PYTHONPATH=/applis/cclib/lib/python3.12/site-packages xvfb-run -a python -W ignore $C/cli.py -c report.yaml > run.log 2>&1
echo "exit $?"; tail -n 5 run.log
