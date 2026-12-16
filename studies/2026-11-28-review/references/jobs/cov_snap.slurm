#!/bin/bash
# usage: sbatch -J cov_fast jobs/cov_tests.slurm "not slow"   |   sbatch -J cov_slow jobs/cov_tests.slurm slow
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH -t 6:00:00
#SBATCH --exclude=cn07,cn08
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/references/jobs/%x-%j.out
R=/home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/references; REPO=/home/mcadmin/quchemreport_qmckl_20261119
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 PYTHONDONTWRITEBYTECODE=1
export COVERAGE_CORE=sysmon COVERAGE_PROCESS_START=${COVRC:-$R/coverage/coveragerc} PYTHONPATH=$R/coverage/startup:/home/mcadmin/outils/pylib_coverage
cd $REPO && xvfb-run -a python -m pytest -q -p no:cacheprovider -m slow -k snapshot 2>&1 | grep -v pkg_resources | tail -15
echo "pytest exit ${PIPESTATUS[0]} on $(hostname)"
