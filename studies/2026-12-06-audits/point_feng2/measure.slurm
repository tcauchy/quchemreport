#!/bin/bash
# F-ENG-2 gain (14/12/2026): BEFORE and AFTER checkouts run one after the other on the same node, camphor_g09
# (snapshot case, as tests/snapshot.py runs it) then [6]helicene (point_memory YAML, NTO off).
# usage: sbatch measure.slurm BEFORE_CHECKOUT AFTER_CHECKOUT
#SBATCH -J feng2-measure
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=60G
#SBATCH --constraint=avx2
#SBATCH -t 12:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_feng2/%x-%j.out
P=/home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_feng2
HEL=/home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_memory/runs/helicene6_off.yaml
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
export PYTHONPATH=/applis/cclib/lib/python3.12/site-packages
echo "node $(hostname)"
for which in before after; do
  [ $which = before ] && C=$1 || C=$2
  R=$P/runs_$SLURM_JOB_ID/$which; rm -rf $R; mkdir -p $R/camphor $R/helicene
  echo "== $which: $(git -C $C rev-parse --short HEAD) $(git -C $C status --short --untracked-files=no | wc -l) modified"
  echo "free at start: $(free -g | awk '/Mem:/{print $7" GiB available"} /Swap:/{print $3" GiB swap used"}' | tr '\n' ' ')"
  # camphor_g09: the YAML and command of tests/snapshot.run_case
  (cd $C && PYTHONPATH=$C:$PYTHONPATH python -c "
import yaml, sys; from tests import snapshot
yaml.safe_dump(snapshot.case_config('camphor_g09'), open('$R/camphor/report.yaml', 'w'), sort_keys=False)
import os; cfg = snapshot.case_config('camphor_g09'); print(os.path.dirname(os.path.dirname(os.path.dirname(cfg['logfiles'][0]['path']))))" > $R/camphor/data_dir)
  (cd $R/camphor && PYTHONPATH=$C:$PYTHONPATH xvfb-run -a python $P/sample_rss.py rss.tsv -- python -W ignore $C/tests/snapshot_run.py report.yaml $R/camphor $(cat data_dir) > run.log 2>&1; echo "camphor_g09: $(tail -n 1 run.log)")
  # [6]helicene: the point_memory YAML, output in this run directory
  sed "s|output_path: .*|output_path: $R/helicene/output|" $HEL > $R/helicene/report.yaml
  (cd $R/helicene && xvfb-run -a python $P/sample_rss.py rss.tsv -- python -W ignore $C/cli.py -c report.yaml > run.log 2>&1; echo "helicene6: $(tail -n 1 run.log)")
  echo "free at end: $(free -g | awk '/Mem:/{print $7" GiB available"} /Swap:/{print $3" GiB swap used"}' | tr '\n' ' ')"
done
