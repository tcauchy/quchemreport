# Expected snapshot differences, completeness with Y (written 10/12/2026, before coding)

Prediction from the logs of the 12 cases (prediction_12_cases.txt): only gaussian/h2co/TD_T.log and
gaussian/h2co/OPT_ET1.log print de-excitations Y, each for its state 2:
TD_T T2: sum X^2 1.0351 -> X^2 - Y^2 0.9937; OPT_ET1 state 2: 1.0889 -> 0.995. Both stay >= 0.99:
no warning, no section status changes.

## Commit 1 [science] sum X^2 - sum Y^2
- values.json: derived.excited_states.amplitude_norms of those two states, in the cases that have the
  logs: h2co_nopictures (TD_T, OPT_ET1), h2co_si (TD_T, OPT_ET1), h2co_pov (TD_T), h2co_nto (TD_T);
  h2co_nto: also NTOState.x_norm of TD_T state 2 if NTO are built for it. Nothing else.
- results.json: the keys renamed (sum_x2_printed -> amplitude_norm_printed, NTO sum_x2 ->
  amplitude_norm) in the 12 cases, and the values above in the four H2CO cases.
- report.tex identical in the 12 cases (no state crosses 0.99); PNG identical.

## Correction of the prediction of commit 1 (check 62696, read 11/12/2026)
62696 matched the prediction in values and results.json, except h2co_nto report.tex: the NTO caption
prints the norms ("T2 1.035" -> "T2 0.994"); the prediction had missed that the caption shows them.
Provenance lines aside, that is the only report.tex line that changed. No other surprise.

## Commit 1b [presentation] the wording follows the definition (written 11/12/2026, before coding)
Commit 1 changed the value but left "sum of the squared amplitudes / sum X^2" in the texts (gap of commit 1
against PLAN.md point 1: "the warning, section_status and the JSON follow"). Texts changed, values not:
- report.tex: the warning sentence "(sum of the squared amplitudes in parentheses ...)" in acetone_orca 1,
  camphor_g09 2, camphor_orca 2, h2co_nto 1, h2co_pov 1, h2co_si 1, hcfclbr_g09 2, hcfclbr_orca 1,
  o2_orca 1; the NTO caption "Sum of the squared printed amplitudes X ..." in h2co_nto (2 lines).
  h2co_nopictures, hcn_ts, o2_g09: report.tex identical.
- values.json / results.json: the reason strings of section_status containing "sum of their squares"
  (camphor_g09, camphor_orca, h2co_nopictures, h2co_nto 2, h2co_pov, h2co_si, hcfclbr_g09, hcfclbr_orca,
  o2_g09, o2_orca); acetone_orca and hcn_ts: none. No number changes. PNG identical.

### Correction of the 1b prediction (read 11/12/2026, check 62712, before the other cases finished)
Missed: the section status table, printed in report.tex (minimal layout), shows the status reason.
h2co_nopictures report.tex changes on that line only (the prediction said identical). Same for every
report.tex holding "sum of their squares" (list below, from grep on the snapshots).
- camphor_g09
- camphor_orca
- h2co_nopictures
- h2co_nto
- h2co_pov
- h2co_si
- hcfclbr_g09
- hcfclbr_orca
- o2_g09
- o2_orca
