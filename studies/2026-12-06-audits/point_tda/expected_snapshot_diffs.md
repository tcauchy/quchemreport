# TDA/ORCA commit: expected snapshot differences (against the regenerated snapshots of 79e51fa)

Written 14/12/2026 BEFORE the check. Rule: every log with a checked printing cutoff; |c| > 1e-3 (ORCA weight > 1e-6)
-> values and NTO approximate; |c| > 1e-4 (ORCA weight > 1e-8) -> transition densities approximate (where drawn).
All the ORCA TD / OPT_ES logs of the snapshots use the default tprint 0.01; o2_g09 OPT_ES1_TDA.log is Gaussian TDA
at 0.1. No value, no picture may change: report.tex, <case>_results.json (section_status) only.
values.json: full_tddft removed (logdata and computed_data); printing_limits gains quantity and package, and is
filled for the ORCA logs and o2_g09 OPT_ES1_TDA.log.

| case | status rows | captions / text |
|---|---|---|
| all | "(full TD-DFT; IOp(9/40=4) prints them)" -> "(IOp(9/40=4) prints them)" in the Gaussian rows | every "tprint 1e-6" -> "tprint 1e-8" (acetone_orca 1, camphor_g09 4, camphor_orca 4, h2co_nto 2, h2co_pov 2, h2co_si 2, hcfclbr_g09 3, hcfclbr_orca 2, o2_g09 1, o2_orca 2) |
| o2_g09 | emission computed -> approximate OPT_ES1_TDA.log (values and transition densities) | emitting caption + Gaussian sentence (0.1) |
| acetone_orca | emission computed -> approximate OPT_ES1.out (values and TDEN), OPT_ET1_SOC.out (values) | emitting caption + ORCA sentence ("of weight below 0.01 ... tprint 1e-8 in the %tddft block") |
| camphor_orca | excited_states + approximate TD.out (values and TDEN); emission computed -> approximate OPT_ES1.out (values and TDEN) | 2 captions + ORCA sentence |
| hcfclbr_orca | excited_states + approximate TD_SOC.out (values and TDEN) | TDEN caption(s) of TD_SOC + ORCA sentence ("continued" caption unchanged) |
| o2_orca | excited_states + approximate TD.out (values and TDEN); emission computed -> approximate OPT_ES1.out (values and TDEN) | 2 captions + ORCA sentence |
| hcn_ts | none | report.tex identical |
| h2co_*, hcfclbr_g09, camphor_g09 | only the reason wording above | only tprint 1e-8 |

## Check 63070 on ebe43f6 (read 14/12/2026): 12/12 as predicted

0 OTHER value difference in every case: only full_tddft (removed), printing_limits (quantity, package; filled for
the ORCA TD/OPT_ES logs and o2_g09 OPT_ES1_TDA.log) and section_status; no file other than report.tex and
<case>_results.json; no PNG. "tprint 1e-6" in report.tex: acetone_orca 1, camphor_g09 4, camphor_orca 4, h2co_nto 2,
h2co_pov 2, h2co_si 2, hcfclbr_g09 3, hcfclbr_orca 2, o2_g09 1, o2_orca 2 -> 0 everywhere. ORCA sentence ("of
weight below 0.01 ... tprint 1e-8 in the %tddft block"): acetone_orca +1 (emitting caption), camphor_orca +2,
hcfclbr_orca +1 (TD_SOC), o2_orca +2; o2_g09 +1 (emitting TDA caption, Gaussian sentence). Status rows: as the
table (acetone_orca emission OPT_ES1.out values + TDEN, OPT_ET1_SOC.out values; camphor_orca, o2_orca TD.out +
OPT_ES1.out; hcfclbr_orca TD_SOC.out; o2_g09 emission OPT_ES1_TDA.log); "(full TD-DFT; " removed from every
Gaussian row. hcn_ts: report.tex identical. Fast 63071 on ebe43f6: 650 passed (654 on 79e51fa: 39 -> 35 tests
collected in test_full_tddft_printing + test_section_status -> test_printing_limits + test_section_status).
