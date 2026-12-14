# Printing cutoff of the excitation amplitudes: Gaussian full TD-DFT, TDA, ORCA (December 2026)

Study behind `parameters.PRINTED_AMPLITUDE_VALUES_CUTOFF` (1e-3) and `PRINTED_AMPLITUDE_TRANSITION_DENSITY_CUTOFF`
(1e-4), used by `data_enrichment.excited_states.printing_limits`. Part 1 (this folder): Gaussian full TD-DFT.
Part 2 (`tda/`): Gaussian and ORCA TDA, and the residual error of IOp(9/40=4). Full TD-DFT has de-excitation amplitudes Y, which
Gaussian prints, like X, only above the printing cutoff `IOp(9/40=N)` (|c| > 10^-N, default 0.1). The question:
from which cutoff are the pictures and values built from the printed amplitudes approximate? Run on
14/12/2026 on the cluster of the maintainer with the installed code ab30d67; the paths in `tools/` are those
of that cluster. Continues [the study of 08/12/2026](../2026-12-08-amplitude-completeness/), whose logs
printed with every amplitude are reused. `FINDINGS.md` gives the numbers.

## Decision (Thomas Cauchy, 14/12/2026)

For a Gaussian full TD-DFT log (route keyword TD; part 1 restricted the rule to it with `scanlog.full_tddft`, removed when part 2 extended it to every log with signed amplitudes):

| printing cutoff |c| | density differences, Lambda, d_CT, q_CT, norm, NTO | transition densities |
|---|---|---|---|
| above 1e-3 (default 0.1) | approximate | approximate |
| 1e-4 < c <= 1e-3 (`IOp(9/40=3)`) | computed | approximate |
| at most 1e-4 (`IOp(9/40=4)` or more) | computed | computed |

Two thresholds, so that values that are almost exact at 1e-3 are not called approximate. The status of the
sections (excited states, NTO, emission) and the captions say it, with the sentence "Amplitudes below X not
printed: approximate shapes; for more resilient results print in Gaussian every amplitude with
IOp(9/40=4)", X the cutoff found in the log.

## Part 2: TDA and ORCA (Thomas Cauchy, 14/12/2026)

`tda/FINDINGS.md`: ORCA 7.0 TDA (45 states; `tprint 1e-10` reference) and Gaussian 09 TDA (25 states;
`IOp(9/40=5)`, which Gaussian 09 TDA prints down to 1e-4 only) behave as full TD-DFT: at |c| = 1e-3 the values
and NTO are exact, the transition density up to 15-16 % off; at 1e-4 within 1.3 %. The residual error of
`IOp(9/40=4)` in full TD-DFT (push-pull n = 6 against `IOp(9/40=5)`) is at most 3.5 % on the transition density.
Decision: the same two thresholds for every log with signed amplitudes; ORCA states its cutoff on the weight,
so `tprint 1e-6` (|c| 1e-3) for everything but the transition densities and `tprint 1e-8` (|c| 1e-4) for all;
the report advises `tprint 1e-8` (it advised `tprint 1e-6` before). Contents: `tda/inputs/<case>/TD_ref.inp`,
`tda/tools/` (tprint_test.slurm, run_references.slurm, compare_tda.py and .slurm, cases.txt, analyse_tda.py,
logs.sha256), `tda/results/`.

## Contents

- `tools/cases.txt`: the 7 Gaussian 09 logs printed with `IOp(9/40=4)` (65 states): O2, push-pull
  H2N-(CH=CH)n-NO2 n = 1 and 6, ferrocene (runs of the study of 08/12), H2CO and HCFClBr (also in
  `tests/data/gaussian/*/TD_full.log.gz`), acetone. `tools/logs.sha256`: their SHA-256 (logs not kept here).
- `tools/compare_cut.py`, `tools/compare_cut.slurm`: the report's `ES_densities` with every printed amplitude
  (reference) and with X and Y truncated to |c| > 0.001 and > 0.1 as Gaussian prints them (|c| x sqrt(2) in
  cclib for a restricted calculation), same orbitals, grid 0.15 bohr: relative L2 error of the transition
  density and of the density difference, Lambda, d_CT, norm. `tools/analyse_cut.py` -> `results/analyse_cut.txt`.
- `tools/compare_nto.py`, `tools/compare_nto.slurm`: the report's `nto.build_nto_pairs` (X + Y) the same way:
  weight of the first pair, overlaps of its hole and electron with the reference (MO basis).
  `tools/analyse_nto.py` -> `results/analyse_nto.txt`.
- `results/<case>.jsonl`, `results/nto/<case>.jsonl`: one JSON line per state.

To rerun: `sbatch --array=0-6 tools/compare_cut.slurm` and `tools/compare_nto.slurm` (paths of `cases.txt`
and of the output folder to adapt), then the two analysis scripts.

## Not measured

Gaussian TDA below 1e-4 (Gaussian 09 does not print it).
