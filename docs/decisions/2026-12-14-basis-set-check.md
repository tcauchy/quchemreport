# Comparison of the basis sets of the log files

- Date: 2026-12-14
- Status: accepted
- Kind: science (see CONTRIBUTING.md)
- Code: `quality_check_engine.conformity._basis_set_differences`, `check_theory`
- Study: probe of every log of `tests/data` (160 steps), `validation/audits_20261206/point_basis` (not in the
  repository: `probe_basis.py`, `probe_basis.tsv`, `FINDINGS.md`); tests `tests/test_basis_set_check.py`

## Problem

`check_theory` compared the basis sets printed in the logs (exponents and coefficients that cclib reads as
`gbasis`), and only between the logs that print them (Gaussian `gfprint`, ORCA `Print[P_Basis]`). Found by
the audit of 11/12/2026 (F-SCI-1), confirmed on real logs:

1. a log that does not print its basis set escaped the check: `gaussian/h2o/H2O_OPT_basis2` (B3LYP/SVP,
   24 basis functions, printed) with `gaussian/dispersion/B3LYP` (B3LYP/6-31G(d), 19 functions, not printed)
   passed. A usual set (optimization with `pop=full gfprint`, then TD or ions without it) was not checked, and
   the ionization potential, electron affinity and Fukui functions could mix two basis sets;
2. spherical and Cartesian functions are not told apart by the printed basis set: `gaussian/mixed` 6-31G(2df)
   `5D 10F` (62 functions) and `6D 7F` (60) have the same printed basis set and the same name, and passed,
   although their orbitals and grids are those of different basis sets.

## What the logs give (probe)

- Name (cclib `metadata["basis_set"]`): 158 of 160 steps; missing for Gaussian `Gen` / `pseudo=read`. Gaussian
  gives its own name (`6-31G(d)`, `SVP`, `def2SVP`), ORCA the keyword of the input as typed (`def2-SVP`).
- Number of basis functions (cclib `nbasis`): every step. For one molecule and one basis set it is the same in
  every log of the probe.
- Printed basis set: absent for 24 steps.

## Decision (Thomas Cauchy, 14/12/2026)

The basis sets differ, and the report stops, when:

1. the numbers of basis functions differ;
2. the printed basis sets differ, between the logs that print them (as before);
3. the names differ (in lower case), for a pair of logs of which one at least does not print its basis set;
   a missing name is not compared.

Names are not compared when both logs print their basis set: the printed basis sets decide, and two names can
be synonyms (ORCA keeps the keyword as typed: `6-31G*` and `6-31G(d)` would stop a report wrongly). The
message gives the reason in parentheses, and the name and number of functions of every log.

## When to reconsider

- A program that gives neither the number of basis functions nor the name: nothing is compared for its logs.
- Two basis sets with the same name, the same number of functions and no printed basis set (a modified basis
  set under a standard name): not detected.
