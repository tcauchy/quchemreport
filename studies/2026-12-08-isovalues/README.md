# Iso-value study (December 2026)

Study behind [docs/decisions/2026-12-08-isovalues.md](../../docs/decisions/2026-12-08-isovalues.md):
the iso-values of the 3D pictures (MO, NTO, EDD, transition density, Fukui functions, dual
descriptor). Run on 07-08/12/2026 on the cluster of the maintainer with the code of commit d62342e
(a frozen copy); the paths in `tools/` are those of that cluster.

## Contents

- `STUDY_JOURNAL.md`: the journal of the study (definitions, jobs, checks of the calculations).
- `tools/`: `measure_run.py` (runs a report and measures every iso-surface picture on the grid
  given to the drawing function), `analyse.py` (tables), `board_run.py` and `make_boards.py` (the
  same pictures redrawn under each candidate rule, assembled in boards), `make_config.py` (the
  cases), `make_geometries.py` and `make_inputs.py` (the new calculations), Slurm scripts.
- `measures/<case>.jsonl.gz`: one line per picture (442 pictures): maxima of each sign, share
  enclosed at fixed candidate values, common iso-values enclosing 50/70/80/90 %, per-sign
  iso-values, iso-values used by the former rule.
- `analyse_20261208.txt`: output of `tools/analyse.py` (shares per kind, rates of the bounds).
- `boards_rules_A_B/`: pictures under the former rule, fixed values 0.05 / 0.0025 and
  0.03 / 0.001, and the rules A = min(0.05 | 0.0025, iso of 50 %) and B = min(0.03 | 0.001, iso
  of 70 %); `boards_rule_T/`: former rule, fixed 0.05 / 0.0025 and the rule chosen (T). JPEG
  copies of the boards; `*.board.jsonl`: iso-value and share of each picture of the boards.
- `inputs/`: Gaussian 09 inputs and start geometries of the new calculations (push-pull
  H2N-(CH=CH)n-NO2, n = 1, 2, 3, 4, 6, 8, all-trans, and ferrocene; PBE0/6-31G(d), pop=full
  gfprint: OPT freq, TD 10 singlets, cation and anion single points for the Fukui functions).

## Cases

Logs of `tests/data` (H2CO, HCFClBr, O2, (1R,4R)-camphor Gaussian 09 and ORCA 6.1, acetone ORCA,
biphenyl: no MO coefficients, so no picture), azulene (Gaussian 09, PBE0/6-311+G(2d,p): logs not
distributed) and the new calculations above. Checks of the new calculations: every log ends
normally; no imaginary frequency except ferrocene (one at -26 cm-1: rotation of the rings in the
eclipsed D5h geometry kept by symmetry; Fe-C 2.024 A); <S^2> of the doublets 0.77-0.84 before
annihilation.

The logs and grids (several GB) are not kept in the repository.
