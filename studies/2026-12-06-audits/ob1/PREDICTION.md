# OB1 [science] (formula_without_charge): expected differences

Written 15/12/2026 before any check. No snapshot case has an ion of charge 3 or more: for |charge| <= 2,
formula.rstrip("+-") gives exactly what the four former branches gave (H2O, H2O+ -> H2O, H2O-- -> H2O...).
- 12 snapshot cases: no difference (environment, values, files, report.tex).
- Fast tests: + tests/test_formula_charge.py (3 tests; the two real-log tests fail on d86a213:
  formulas_nocharges ['H2O', 'H2O+'] / ['H2O', 'H2O-'], checked 15/12 in the ob1 worktree).
- cli.py with H2O_OPT (opt, reference) + H2O_SP3plus (sp): before, stops at the formula check ("not all of the
  same molecule"); after, the formula check passes ("Detected formula: ... H2O"), the run goes on.
