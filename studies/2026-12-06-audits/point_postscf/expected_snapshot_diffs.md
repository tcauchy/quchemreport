# F-SCI-2 commit: expected snapshot differences

Written 14/12/2026 before any check. Every log of the 12 snapshot cases is DFT with a functional read (sweep
of tests/data, sweep_level_of_theory.txt), so level_of_theory gives the same label as functional_label before:
no case stops or loses a log, no value, file or report.tex changes. Fast tests: + tests/test_level_of_theory.py,
test_conformity_messages label "level of theory not read".

## Commit 3 [presentation] (method names in the computational details)
Written before its check: every snapshot log has method DFT and a functional: the row stays "DFT"; no change.

## f5dbd31 [science] (logs without SCF energy refused)
Written before its check: no snapshot log lacks an SCF energy (sweep_no_scf.txt): no change.
