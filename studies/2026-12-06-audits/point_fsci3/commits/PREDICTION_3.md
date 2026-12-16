# F-SCI-3 commit 3 [calibration] (curve of the other gauge, "gauges disagree" flag, 10 %): expected snapshot differences

Written 15/12/2026 before any check, against the snapshots regenerated for commit 2 (389fdd0). Inputs:
calibrate.tsv (measure per log, same grid and width as the report) and the R of the emitting states (scratch
read_steps: gaussian camphor OPT_ES1 S1 +2.12 / +2.08; orca6 camphor OPT_ES1 S1 +3.11 / -3.73; orca6 acetone_soc
OPT_ES1 S1 +0.030 / +0.024, OPT_ET1_SOC S1 -0.0 / 0.0).

## Every case (12)
- values: new fields only, no old value changes: derived.excited_states.other_gauge_rotatory_strengths,
  CD_spectrum_other_gauge, gauge_disagreement, gauge_disagreement_cm, CD_gauges_disagree;
  derived.optimized_excited_states.CPL_spectrum_other_gauge, CPL_rotatory_strengths, CPL_gauge_disagreement,
  CPL_gauges_disagree (lists of None where no CD / CPL curve is computed).
- <case>_results.json: every log gains "excited_states_method" and "chiroptical_spectra" (null without rotatory
  strengths), so its hash changes in every case where export_json is on (hcn_ts included: two null keys).

## Chiral cases: CD and CPL drawn
| case | spectrum | measure (calibrate.tsv) | flagged | picture | caption |
|---|---|---|---|---|---|
| camphor_g09 | CD of TD | 0.0 | no | unchanged | unchanged |
| camphor_g09 | CPL of OPT_ES1 | 0 (S1 +2.12 / +2.08) | no | unchanged | unchanged |
| camphor_orca | CD of TD | 1.00 (166 nm, length curve) | yes | dashed R(velocity) curve + legend | "Dashed: ... a band of 100 % of the largest, at 166 nm (threshold 10 %) ..." |
| camphor_orca | CPL of OPT_ES1 | 1 (S1 +3.11 / -3.73) | yes | dashed R(velocity) curve + legend | "Dashed: ... (R(length) +3.11, R(velocity) -3.73) ..." |
| hcfclbr_g09 | CD of TD | 0.0 | no | unchanged | unchanged |
| hcfclbr_orca | CD of TD_SOC | 1.00 (143 nm, velocity curve) | yes | dashed R(velocity) curve + legend | "Dashed: ... 100 % ... at 143 nm ..." |
- text files of these drawn spectra (log<k>-UV-Abso-CD-Spectrum.txt, log<k>-UV-Abso-CD-Emi-Spectrum.txt): new
  header naming the gauge of each Delta-epsilon column and a fifth column, the other gauge (numbers, since every
  one of these logs gives both gauges); the first four columns unchanged.
- results.json of camphor_orca and hcfclbr_orca: the warnings list gains the CD (and camphor CPL) warnings;
  gauges_disagree true for the flagged logs, false for the g09 logs.
- report.tex: only the captions of the flagged spectra (3 captions); and <case>_full_report.tex accordingly.

## Achiral cases (acetone_orca, h2co_*, o2_*, hcn_ts)
- No CD or CPL drawn: pictures, text files and report.tex unchanged. acetone_orca: its ORCA noise R give CD /
  CPL curves in the values (as today), so the new disagreement fields hold numbers there, without warning
  (chiroptical false). Gaussian h2co / o2: R = 0 in both gauges, no CD curve, the new fields None.

## Check result (job 63310, fast 63311 = 697 passed; read 15/12/2026)
As predicted in every case. The 9 new fields only in the values of the 12 cases (no old value changes);
results.json changes in the 12 cases. camphor_orca: CD (TD) and CPL (OPT_ES1) pictures with the dashed R(velocity)
curve and legend (looked at), their two text files, captions "a band of 100 % of the largest, at 166 nm" and
"(R(length) +3.11, R(velocity) -3.73)", JSON gauges_disagree true for TD.out and OPT_ES1.out, the two warnings in
results.json. hcfclbr_orca: CD picture dashed, text file, caption "100 % ... at 143 nm". camphor_g09 and
hcfclbr_g09: only their CD/CPL text files (fifth column) and results.json; pictures and report.tex unchanged.
Achiral cases and hcn_ts: results.json only.
