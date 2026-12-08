Journal of the study as written during it, in the working folder of the review (validation/revue_complete_20261128/point_2b, not in the repository): the scripts are now in tools/, the inputs in inputs/, census.jsonl, analyse.txt, analyse2.txt and the per-case results in results/; the logs (runs/, existing/) are not kept.

# Point 2b, part 1: census of sum X^2 (08/12/2026, approved by Thomas Cauchy: "oui, lance la mesure")

Read only, code 91cd8a1. census.py (parser of the report: scanlog.logfile_to_obj, X only after
split_deexcitations, as excited_states.incomplete_amplitudes_warning), logs.txt (60 logs: tests/data,
isovalue study, dyes, aminobenzaldehyde, ORCA tprint/RPA runs), census.jsonl (516 states; H2O_OPT_ES.log
not read: "****" overflow in the log), analyse.py -> analyse.txt. Printing classified from the input
echo: Gaussian overlay line " 9/...40=" (the route is wrapped), ORCA tprint < 0.01.

| program | mode | printing | states | >=1 | 0.999-1 | 0.995-0.999 | 0.99-0.995 | 0.95-0.99 | <0.95 |
|---|---|---|---|---|---|---|---|---|---|
| Gaussian | TDA | default | 10 | 0 | 1 | 4 | 4 | 1 | 0 |
| Gaussian | full | all printed | 40 | 40 | 0 | 0 | 0 | 0 | 0 |
| Gaussian | full | default | 263 | 20 | 5 | 46 | 25 | 112 | 55 |
| ORCA | TDA | all printed | 15 | 0 | 15 | 0 | 0 | 0 | 0 |
| ORCA | TDA | default | 168 | 0 | 0 | 36 | 31 | 96 | 5 |
| ORCA | full (RPA) | any | 20 | - | - | - | - | - | 20 (no finite amplitude) |

- Smallest printed |c| with default printing: Gaussian 0.112, ORCA 0.101 (thresholds |c| 0.1, weight 0.01).
- With default printing, almost no state reaches 0.999: ORCA TDA 0/168, Gaussian 26/273 (20 of them >= 1,
  full TD-DFT). Every log with all the amplitudes printed is >= 0.999 (ORCA TDA 15/15, Gaussian 40/40).
- Band 0.99-0.999 (no warning today): ORCA TDA 67/168 (40 %), Gaussian 79/273 (29 %).
- The AMP1 state (O2 ORCA T3, 0.9953) is in the same band as h2co ORCA S1 (0.9970, one amplitude 0.9985,
  nothing missing that matters): the sum alone does not separate them.
- ORCA full TD-DFT (tda false): cclib gives no finite amplitude (NaN weights; patch on hold until ORCA 7.0):
  out of this point.
Consequence: a threshold of 0.999 would amount to "warn whenever the default printing was used" (all
ORCA TDA states, ~90 % of Gaussian ones). Whether that is right depends on the error of the pictures in
the 0.99-0.999 band: part 2 (to propose) measures it against logs with all the amplitudes printed.

# Point 2b, part 2: error of the pictures from the default-printed amplitudes (08/12/2026, approved: "oui, lance la partie 2")

Read only, code 91cd8a1 (tracked files clean). runs/: 8 cases run twice from the same start (ORCA same xyz,
Gaussian same OPT.chk), TD_default (input of tests/data / isovalue study unchanged) and TD_all (+ tprint 1e-6
/ IOp(9/40=4)); job 62065, 16/16 normal; TD_default reproduces the original logs (0.000 cm-1 on every state),
TD_all = TD_default in energies and oscillator strengths. Plus existing pairs Gaussian h2co, hcfclbr, acetone.
compare.py (job 62073, 11 cases, 100 states): the all-printed log truncated to the default printing (Gaussian
|c| > 0.1 as printed = 0.1 sqrt(2) on cclib's values for restricted, found on h2co S4; ORCA weight > 0.01)
reproduces the default log exactly (0 missing / extra configuration, identical amplitudes), except Gaussian O2
S4/S5 (degenerate pair mixed differently by the two runs; the measure uses only the all-printed log). Then the
report's ES_densities with truncated vs all amplitudes, same orbitals, grid 0.15 bohr. analyse2.py -> analyse2.txt.

| sum X^2 printed | states | EDD rel. L2 median / max | rho_T (X truncation) median / max | rho_T Gaussian TD-DFT (X and Y truncated) median / max |
|---|---|---|---|---|
| >= 0.999 | 6 | 0.10 / 0.16 | 0.04 / 0.05 | 0.08 / 0.17 |
| 0.995-0.999 | 24 | 0.07 / 0.15 | 0.06 / 0.38 | 0.10 / 0.79 |
| 0.99-0.995 | 20 | 0.06 / 0.12 | 0.14 / 0.38 | 0.10 / 0.69 |
| 0.98-0.99 | 12 | 0.09 / 0.25 | 0.20 / 0.47 | 0.20 / 0.70 |
| 0.95-0.98 | 33 | 0.11 / 0.21 | 0.37 / 0.79 | 0.43 / 1.26 |
| < 0.95 | 5 | 0.21 / 0.28 | 0.37 / 0.47 | 0.61 / 0.75 |

1. No value of the threshold separates good from bad pictures: the transition density error grows steadily
   with the missing weight (Spearman +0.80 to +0.83) but without a step; in 0.99-0.999 (no warning today) it
   reaches 38 % (X alone) and 79 % (Gaussian TD-DFT, O2 S6). The EDD error hardly follows the sum (Spearman
   +0.3 to +0.4): 3-16 % in every band; O2 13-16 % with 0.2-0.5 % of the weight missing (small EDD of an
   excitation within degenerate pi/pi*, relative error inflated).
2. Full TD-DFT (Gaussian): the default log prints almost no de-excitation Y; about half the transition
   density error comes from the missing Y (X all, Y cut: up to 49 %), which sum X^2 does not see; sum X^2
   printed can even exceed 1 (O2 1.011, ferrocene 1.013). The EDD barely depends on Y (<= 3 %).
3. d_CT: |difference| median 5-12 pm per band, but 100-250 pm on some states (push-pull n6 S1 634/768,
   S2 205/87, S6 490/738 pm; acetone S5 100/64).
4. AMP1 confirmed: O2 ORCA T3 zero with every amplitude (max 0.000 of the log), 5.4 % of the log's maximum
   from the printed ones; Gaussian O2 T3 zero both ways.
5. With every amplitude printed, sum X^2 - sum Y^2 = 0.9995-1.0000 on all 100 states.
Not measured: NTO (built from the same printed X).
