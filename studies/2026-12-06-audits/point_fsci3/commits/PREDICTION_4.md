# F-SCI-3 commit 4 [science] (both dissymmetry factors): expected snapshot differences

Written 15/12/2026 before any check, against the snapshots of 28c7e07 (commit 3 regenerated).

## Chiral cases with transition densities (camphor_g09, camphor_orca, hcfclbr_g09, hcfclbr_orca)
- values: in derived.excited_states.transition_dipoles (selected states with a transition density) and
  derived.optimized_excited_states.transition_dipoles (emitting state, camphor cases), the key "dissymmetry" is
  renamed "dissymmetry_length" (same values) and "dissymmetry_velocity" is added (a number for every state:
  every one of these logs gives velocity dipoles). No other value changes.
- report.tex: the labels of the transition density pictures go from "$g = ...$" to "$g(\mathrm{length}) = ...$,
  $g(\mathrm{velocity}) = ...$" (+ "(sign uncertain)" unchanged where it was), and the caption sentence
  "g is given with R(length) ..." becomes "...: g(length), the g of the arrows drawn. g(velocity) = ...".
- results.json: two new keys per state, dissymmetry_factor_length / _velocity (numbers for the states with a
  transition density, null elsewhere).
- No picture or text file changes.

## Achiral cases with excited states (acetone_orca, h2co_*, o2_*)
- values unchanged (no magnetic dipole drawn, so no dissymmetry key, as before); report.tex unchanged;
  results.json: the two new keys, null for every state, so its hash changes.

## hcn_ts (no excited state)
- Nothing changes (no excited-state entries in results.json).

## Check result (job 63339; read 15/12/2026)
As predicted. Chiral cases (camphor_g09 12, camphor_orca 18, hcfclbr_g09 21, hcfclbr_orca 18 value differences):
only "dissymmetry" absent / "dissymmetry_length" and "dissymmetry_velocity" present, vertical and emitting states;
dissymmetry_length identical to the former dissymmetry in the 4 cases (4, 6, 7, 6 values; script comparing
tests/snapshots/<case>/values.json.gz of 28c7e07 with runs_ca57f0f). report.tex: the labels "g(length) = ...,
g(velocity) = ..." and the caption sentence; no picture or text file changes. Achiral cases: results.json only;
hcn_ts: nothing. Slow 63309 (6033c9b) = 28 passed.
