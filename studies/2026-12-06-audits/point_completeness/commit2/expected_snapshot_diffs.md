# Commit 2 (printing cutoff of Gaussian full TD-DFT): expected snapshot differences

Written 14/12/2026 BEFORE the check run. Rule (Thomas Cauchy, 14/12): Gaussian full TD-DFT, cutoff > 1e-3 ->
density differences, Lambda, d_CT, q_CT, NTO approximate; > 1e-4 -> transition densities approximate (counted
where drawn: picture option on and a transition dipole for one state at least). Every Gaussian TD/OPT_ES log of
the snapshots is full TD-DFT printed by default (cutoff 0.1), except o2_g09 OPT_ES1_TDA.log (TDA).
No value, no picture, no file other than report.tex and <case>_results.json (section_status) may change.
ComputedData gains comp_details.excited_states.full_tddft and printing_limits (values.json: new keys).

| case | excited_states | nto | emission | report.tex text |
|---|---|---|---|---|
| acetone_orca, camphor_orca, hcfclbr_orca, o2_orca, hcn_ts | unchanged | unchanged | unchanged | identical (values.json: new keys, None) |
| camphor_g09 | + approximate TD.log (values and transition densities) | not requested | computed -> approximate OPT_ES1.log (values and transition densities) | 2 TDEN captions + sentence (0.1) |
| h2co_nopictures | + approximate TD.log, TD_T.log (values only: no pictures) | not requested | computed -> approximate OPT_ES1.log, OPT_ET1.log (values only) | status rows only |
| h2co_nto | + approximate TD.log (values and TDEN), TD_T.log (values only: triplets) | + approximate TD.log, TD_T.log beside the state 4 mark | not requested | 1 TDEN caption + sentence; NTO paragraphs of TD.log and TD_T.log + sentence |
| h2co_pov | + approximate TD.log (values and TDEN), TD_T.log (values) | not requested | unavailable (unchanged) | 1 TDEN caption + sentence |
| h2co_si | + approximate TD.log (values and TDEN), TD_T.log (values) | not requested | computed -> approximate OPT_ES1.log (values and TDEN), OPT_ET1.log (values) | 2 TDEN captions + sentence |
| hcfclbr_g09 | + approximate TD.log (values and TDEN), TD_T.log (values, if no transition dipole: to see) | not requested | unavailable (unchanged) | TDEN captions of the logs that draw them + sentence |
| o2_g09 | + approximate TD.log (values and TDEN) | not requested | computed (unchanged: TDA) | TD.log TDEN caption + sentence; emitting (TDA) caption unchanged |

The existing norm-based "approximate" rows of excited_states and nto stay. h2co_pov / hcfclbr_g09 TD_T: open
shell? no, restricted triplets -> no transition dipole (h2co_pov values.json: TD_T transition_dipoles all None).

## Check 63026 on 79e51fa (read 14/12/2026): 12/12 as predicted

No value difference other than the new fields (full_tddft, printing_limits) and section_status; no file other
than report.tex and <case>_results.json; no PNG. Section status lengths: o2_g09 +1, h2co_nopictures +3, h2co_nto +4,
h2co_pov +2, h2co_si +3, hcfclbr_g09 +2, camphor_g09 +1 (emission computed -> approximate). ORCA cases and hcn_ts:
report.tex identical. Captions with the sentence: h2co_nto 1/1, h2co_pov 1/1, h2co_si 2/2, hcfclbr_g09 1 (+1
"(continued)" caption, short, as before), o2_g09 TD.log only (emitting TDA caption unchanged), camphor_g09 2/2.
NTO paragraphs of h2co_nto: 2/2. Fast 63027 on 79e51fa: 654 passed.
