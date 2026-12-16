# F-ENG-2 (grids only for the selected states): expected snapshot differences

Written 14/12/2026 before any check (plan approved by Thomas Cauchy 14/12: one [refactor] commit, messages unchanged,
gain measured on camphor_g09 and [6]helicene).

Change: transition_densities.ES_densities(indices=...) computes the density difference, transition density and
Lambda of the selected states only (excited_states.compute_ES_transitions_and_EDD passes selected_indices); the
others are None. Every consumer reads the selected states only (pictures, iso-values, table, JSON export).

Expected in the 12 cases: no file, report.tex or environment difference; no value difference, except possibly
rounding-level differences of Lambda (the overlap matrix of lambda_indices is built over fewer orbitals, so its
matrix products may round differently; each O_ia is an independent integral). Section status unchanged:
ES_densities is still a list for every TD log. quchemreport.log (not compared): "Calculating transitions..." now
printed once even when the first state has no amplitudes.
Fast test added: tests/test_transition_density.py::test_only_the_selected_states_are_computed (17 passed with -k
"transition_density or lambda", 14/12, srun 63188).

## Check result (job 63204, read 14/12/2026)

As predicted: no report.tex difference in the 12 cases; Lambda differs at rounding level in one state
(o2_g09 TD S6: 0.9254064134630509 -> ...507), hence the one file difference (o2_g09_results.json: that lambda only,
besides provenance). NOT stated in the prediction (my omission, not a surprise of the code): the snapshot stores
ES_densities of every state, so the non-selected states now appear as None in values.json (10 cases, 3 to 11
states each). selected_only.py checks every case: the states that became None are exactly the non-selected ones,
and every selected state keeps its densities. These are intermediate data read by no report section.
Consequence: the slow snapshot tests of 0ec9d8a (job 63205) fail on these 10 cases until a separate regen commit
(CLAUDE.md rule 8: no regen in the commit that changes the code).
