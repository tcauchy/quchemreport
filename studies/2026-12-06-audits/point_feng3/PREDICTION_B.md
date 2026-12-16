# F-ENG-3 commit B [presentation] (peak memory in the terminal and quchemreport.log): expected differences

Written 15/12/2026 before any check, against the snapshots of a5329c4 (commit A changes none).
- 12 snapshot cases: no difference (environment, values, files, report.tex, results.json): the peak is written
  to the terminal and quchemreport.log only, neither compared (Thomas Cauchy: never in the PDF nor the JSON).
- quchemreport.log of each case: one more info line "Peak memory: X GiB (QuChemReport), Y GiB (largest of POV-Ray
  and pdflatex); ..." at the end, and ", peak memory so far X GiB" on each "Duration of" debug line.
- Fast tests: + tests/test_peak_memory.py (4 tests).
- Plausibility: the peak of each check run (one case per Slurm array task) close to sacct MaxRSS of its task
  (MaxRSS counts the job's processes, xvfb-run included, so equal or a little larger).
