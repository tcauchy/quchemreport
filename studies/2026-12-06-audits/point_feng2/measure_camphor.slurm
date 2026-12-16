#!/bin/bash
# F-ENG-2 gain, camphor_g09 only (15/12/2026): rerun of the camphor half of measure.slurm (job 63206), whose
# camphor runs stopped at the YAML check: tests/datafiles.py extracts the logs into a mkdtemp folder removed
# at the exit of the python that wrote report.yaml. Here the extracted data folder is copied into the run
# folder before that python exits, and report.yaml points to the copy. BEFORE then AFTER on the same node.
# usage: sbatch measure_camphor.slurm BEFORE_CHECKOUT AFTER_CHECKOUT
#SBATCH -J feng2-camphor
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --constraint=avx2
#SBATCH -t 2:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_feng2/%x-%j.out
P=/home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_feng2
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
export PYTHONPATH=/applis/cclib/lib/python3.12/site-packages
echo "node $(hostname)"
for which in before after; do
  [ $which = before ] && C=$1 || C=$2
  R=$P/runs_$SLURM_JOB_ID/$which/camphor; rm -rf $R; mkdir -p $R
  echo "== $which: $(git -C $C rev-parse --short HEAD) $(git -C $C status --short --untracked-files=no | wc -l) modified"
  (cd $C && PYTHONPATH=$C:$PYTHONPATH python -c "
import os, shutil, yaml
from tests import snapshot
cfg = snapshot.case_config('camphor_g09')
tmp = os.path.dirname(os.path.dirname(os.path.dirname(cfg['logfiles'][0]['path'])))
shutil.copytree(tmp, '$R/data')
for entry in cfg['logfiles']:
    entry['path'] = entry['path'].replace(tmp, '$R/data', 1)
yaml.safe_dump(cfg, open('$R/report.yaml', 'w'), sort_keys=False)")
  (cd $R && PYTHONPATH=$C:$PYTHONPATH xvfb-run -a python $P/sample_rss.py rss.tsv -- python -W ignore $C/tests/snapshot_run.py report.yaml $R $R/data > run.log 2>&1; echo "camphor_g09: $(tail -n 1 run.log)")
done
