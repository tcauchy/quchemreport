# F-SCI-3 commit 2 [science] (gauge of the CD and CPL spectra chosen from the method): expected snapshot differences

Written 15/12/2026 before any check. Rule approved by Thomas Cauchy on 15/12/2026: R(velocity) for TD-DFT and RPA
(cclib excited_states_method), R(length) for TDA, CIS, other and unknown methods. Method and gauge of every
excited-state log of the 12 cases computed beforehand (scratch script, read_steps + spectrum_rotatory_strengths):
TD-DFT -> velocity: gaussian camphor TD + OPT_ES1, hcfclbr TD + TD_T, h2co TD, TD_T, OPT_ES1, OPT_ET1, o2 TD;
TDA -> length: every ORCA log (acetone_soc, camphor, hcfclbr TD_SOC, o2) and gaussian o2 OPT_ES1_TDA.

## Every case (12)
values.json: new fields only, every old value unchanged except below:
- logdata: comp_details.excited_states.method of each step with excited states ("TD-DFT" or "TDA");
- computed_data: comp_details.excited_states.method, derived.excited_states.spectrum_rotatory_strengths and
  spectrum_gauge (lists of None for hcn_ts, which has no excited state).

## camphor_g09 and hcfclbr_g09 (chiral, Gaussian full TD-DFT: the spectra move to R(velocity))
- values: spectrum_rotatory_strengths = rotatory_strengths_velocity; the CD spectrum of TD (both cases) and of
  camphor OPT_ES1, and the CPL spectrum of camphor OPT_ES1, change (heights from R(velocity)).
- selection: camphor_g09 unchanged (same states, same reasons, TD and OPT_ES1); hcfclbr_g09 TD same 7 states,
  two CD band positions in the reasons move by 1 nm: S2 "CD - band 199 nm" -> 200 nm, S6 "CD + band 154 nm" ->
  155 nm (selection_reasons; report.tex too if the reasons are printed there).
- files: the CD pictures (and the CPL picture of camphor_g09) change hash; report.tex and its copy
  <case>_full_report.tex change.
- report.tex: CD captions (and camphor_g09 CPL caption) "length gauge, R(length), which depends on the origin of
  the program." -> "velocity gauge, R(velocity), which does not depend on the origin."; in hcfclbr_g09 the
  "open circles" note may change (threshold 0.5 % of the largest stick, now velocity sticks).
  No table changes (the tables give both gauges).

## camphor_orca and hcfclbr_orca (chiral, ORCA TDA: spectra stay in R(length))
- values: no old value changes (spectrum_rotatory_strengths = et_rot).
- report.tex (and <case>_full_report.tex): CD captions (and camphor_orca CPL caption) end "... origin of the
  program: with the Tamm-Dancoff approximation (TDA), R(velocity) is farther from full TD-DFT." No picture change.

## acetone_orca, h2co_nopictures, h2co_nto, h2co_pov, h2co_si, o2_g09, o2_orca, hcn_ts (achiral or no ES)
- No CD or CPL drawn (achiral geometry); R(length) and R(velocity) are 0.0 in every Gaussian log of these cases
  (checked: max |R| 0.0 in h2co TD, TD_T, OPT_ES1, OPT_ET1, o2 TD), so the selection is unchanged.
- values: the new fields only; files and report.tex unchanged.

## Check result (job 63284, fast 63285 = 693 passed; read 15/12/2026)
As predicted, with two precisions:
- every case: the new fields only (+ nto_reference.comp_details.excited_states.method in h2co_nto, the same
  field in the NTO reference model); no old value changes in the 10 other cases; report.tex identical in the
  7 achiral cases and hcn_ts.
- camphor_g09: CD_spectrum of TD (log 3) and CPL_spectrum of OPT_ES1 (log 4) change; OPT_ES1 has no CD
  spectrum (opt_es logs draw emission and CPL only), so my "CD of OPT_ES1" was wrong and harmless. Selection
  unchanged. Files: the CD and CPL pictures, their text files (log3-UV-Abso-CD-Spectrum.txt,
  log4-UV-Abso-CD-Emi-Spectrum.txt: Delta-epsilon column) and <case>_full_report.tex; report.tex: the two
  captions only (length -> velocity sentence).
- hcfclbr_g09: CD of TD changes; selection_reasons S2 199 -> 200 nm and S6 154 -> 155 nm, also in the footnote
  of the transitions table of report.tex (line 287) and in hcfclbr_g09_results.json (the only JSON
  difference besides version/date/paths); CD picture and text file change; CD caption velocity sentence.
  "Open circles" note unchanged.
- camphor_orca, hcfclbr_orca: values unchanged except the new fields; report.tex: the TDA reason in the CD (and
  camphor CPL) captions only; no picture change.
