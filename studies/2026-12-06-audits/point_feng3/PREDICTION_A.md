# F-ENG-3 commit A [refactor] (threads of the run): expected snapshot differences

Written 15/12/2026 before any check. The 12 snapshot cases set resources.nproc 4 (example.yaml) and run in
Slurm jobs with --cpus-per-task=4 and OMP_NUM_THREADS = OPENBLAS_NUM_THREADS = 4, so resolve_nproc returns 4 from
resources.nproc, without warning, and the global threadpool_limits(4) equals the limits already set by the
environment: no difference in any case (environment, values, files, report.tex); the provenance keeps
"resources.nproc": 4. Only quchemreport.log gains the line "4 threads: resources.nproc." (not compared).
Fast tests: + tests/test_nproc.py (4 tests).
Affinity on the cluster (task/affinity, ConstrainCores=yes): job 63345, -c 3, expected sched_getaffinity 3.
Measured (15/12/2026, cn02): sched_getaffinity 4 (whole cores, two hardware threads each), SLURM_CPUS_PER_TASK 3;
the code was corrected to read SLURM_CPUS_PER_TASK first (test_cpus_per_task_wins_over_the_affinity), before
any snapshot check. Rebased on d86a213 (F-SCI-3 commit 5) on 15/12/2026.
