# Completeness of the printed excitation amplitudes (December 2026)

Study behind [docs/decisions/2026-12-08-amplitude-threshold.md](../../docs/decisions/2026-12-08-amplitude-threshold.md):
is the completeness warning of the excitation amplitudes (sum of the printed X^2 below
`nto.X_NORM_COMPLETE_THRESHOLD` = 0.99) a good guard for the pictures built from them (density
differences, transition densities, NTO)? Run on 08/12/2026 on the cluster of the maintainer with the
code of commit 91cd8a1; the paths in `tools/` are those of that cluster. `FINDINGS.md` is the
journal of the study (both parts, with the numbers).

## Contents

- `tools/census.py`, `tools/logs.txt`, `tools/analyse.py`: part 1, the sum of the printed X^2 of
  516 states of 60 logs, by program, TDA / full TD-DFT and printing (default or all amplitudes,
  from the input echo), with the report's parser (`scanlog.logfile_to_obj`).
- `tools/run_td.slurm`, `inputs/<case>/`: part 2, 8 cases run twice from the same start (same xyz for
  ORCA 6.1, same OPT.chk for Gaussian 09): `TD_default.inp` (the input of tests/data or of the
  iso-value study, unchanged) and `TD_all.inp` (the same with `tprint 1e-6` for ORCA,
  `IOp(9/40=4)` for Gaussian). Cases: O2, H2CO, acetone, (1R,4R)-camphor (ORCA, TDA); O2,
  push-pull H2N-(CH=CH)n-NO2 n = 1 and 6, ferrocene (Gaussian, full TD-DFT). Logs not kept
  (27 MB); the default ones reproduce the original logs to 0.000 cm-1.
- `tools/compare.py`, `tools/compare.slurm`, `tools/cases.txt`, `tools/analyse2.py`,
  `tools/show.py`: for each log with all the amplitudes, the amplitudes truncated as the program
  prints them by default (checked against the default log of the same job), then the report's
  `ES_densities` with the truncated and with all the amplitudes, on the same orbitals and grid
  (0.15 bohr): relative L2 error of the density difference and of the transition density, d_CT.
  Also the Gaussian pairs of tests/data (H2CO, HCFClBr) and validation (acetone).
- `tools/logs.sha256`: SHA-256 of every log used (the 60 of the census, the 16 of the runs, the
  acetone pair), so that they can be recognized if found again.
- `results/census.jsonl`, `results/analyse.txt` (part 1); `results/<case>.jsonl` (one line
  `ROW {...}` per state), `results/analyse2.txt` (part 2).
