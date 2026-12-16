#!/bin/bash
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH -t 2:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/references/jobs/%x-%j.out
cd /home/mcadmin/quchemreport_qmckl_20261119
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1
SECONDS=0; tests/run_tests.sh --snapshots-regenerate "$@" 2>&1 | grep -v pkg_resources | tail -20; echo "done in $SECONDS s on $(hostname)"
