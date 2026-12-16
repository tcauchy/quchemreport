#!/bin/bash
# Coverage of all the tests (fast + slow, snapshots included) on the frozen worktree 915226d (E4 survey, 07/12/2026).
# Same method as step 0 (references/jobs/cov_tests.slurm): coverage 7.17.5 from /home/mcadmin/outils/pylib_coverage,
# started in every process by sitecustomize (report subprocesses, MEP workers); line coverage only (sysmon).
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --constraint=avx2
#SBATCH -t 4:00:00
#SBATCH -o /home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_E4/jobs/%x-%j.out
cd /home/mcadmin/quchemreport_wt_cov_915226d || exit 1
echo "checkout: $(git rev-parse --short HEAD) $(git status --short --untracked-files=no | wc -l) modified"
export COVERAGE_CORE=sysmon COVERAGE_PROCESS_START=/home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_E4/coverage/coveragerc PYTHONPATH=/home/mcadmin/quchemreport_qmckl_20261119/validation/revue_complete_20261128/references/coverage/startup:/home/mcadmin/outils/pylib_coverage
SECONDS=0; tests/run_tests.sh all -q -rfEs --tb=short 2>&1 | grep -v pkg_resources > /home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_E4/jobs/${SLURM_JOB_NAME}-${SLURM_JOB_ID}.full.log
tail -3 /home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_E4/jobs/${SLURM_JOB_NAME}-${SLURM_JOB_ID}.full.log
cd /home/mcadmin/quchemreport_qmckl_20261119/validation/audits_20261206/point_E4/coverage && python -m coverage combine --rcfile=coveragerc data && /applis/conda_envs/quchemreport/bin/python -m coverage report --rcfile=coveragerc > report.txt && /applis/conda_envs/quchemreport/bin/python -m coverage json --rcfile=coveragerc -o coverage.json
tail -1 report.txt; echo "done in $SECONDS s on $(hostname)"
