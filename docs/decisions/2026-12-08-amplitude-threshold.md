# Completeness threshold of the printed excitation amplitudes

- Date: 2026-12-08
- Status: accepted (08/12/2026), revised 10/12/2026 and 14/12/2026 (two revisions)
- Kind: calibration (see CONTRIBUTING.md): the threshold is kept, and the printing cutoff of each
  log is shown (presentation); 10/12 science (the norm); 14/12 calibration (two printing cutoffs of
  Gaussian full TD-DFT, then of every log with signed amplitudes: TDA, ORCA)
- Code: `nto.X_NORM_COMPLETE_THRESHOLD` (0.99), `nto.amplitude_norm`, `excited_states.incomplete_amplitudes_warning`,
  `parameters.PRINTED_AMPLITUDE_VALUES_CUTOFF` (1e-3), `parameters.PRINTED_AMPLITUDE_TRANSITION_DENSITY_CUTOFF`
  (1e-4), `parameters.PRINT_EVERY_AMPLITUDE`, `excited_states.printing_limits` (named `FULL_TDDFT_*` in 79e51fa)
- Studies: [studies/2026-12-08-amplitude-completeness](../../studies/2026-12-08-amplitude-completeness/README.md),
  [studies/2026-12-14-full-tddft-printing-cutoff](../../studies/2026-12-14-full-tddft-printing-cutoff/README.md)

## Problem

The density differences (EDD), transition densities and NTO of the excited states are built from
the excitation amplitudes printed in the log. Gaussian prints by default the amplitudes |c| > 0.1,
ORCA the configurations of weight c^2 > 0.01 (`tprint`); the others are missing. The report warns
when the sum of the printed X^2 of a state is below 0.99. On O2 (ORCA 6.1, T3) a state whose
transition density is zero by symmetry was drawn with a residual of 5 % of the other states, its
sum being 0.995: no warning (known error AMP1, docs/known_errors.md; since the revision of 14/12/2026 the
printing cutoff of the log marks these pictures approximate, and AMP1 was closed on 15/12/2026, see
docs/capabilities.md). Should the threshold be raised?

## Options

Part 1, census of 516 states of 60 logs (`results/analyse.txt`): with the default printing, no
ORCA TDA state reaches 0.999 (0/168) and 26/273 Gaussian ones (20 of them above 1, full TD-DFT);
every state of the logs with all the amplitudes is above 0.999. 40 % of the ORCA states and 29 % of
the Gaussian ones lie in 0.99-0.999 (no warning today).

Part 2, 100 states of 11 cases (O2, H2CO, acetone, camphor ORCA TDA; O2, H2CO, HCFClBr, acetone,
push-pull n = 1 and 6, ferrocene Gaussian full TD-DFT): pictures from the amplitudes printed by
default against those from all the amplitudes, same orbitals and grid (`results/analyse2.txt`).
Relative L2 error, median / maximum:

| sum X^2 printed | states | EDD | transition density (X truncation) | transition density (Gaussian TD-DFT, X and Y) |
|---|---|---|---|---|
| >= 0.999 | 6 | 0.10 / 0.16 | 0.04 / 0.05 | 0.08 / 0.17 |
| 0.995-0.999 | 24 | 0.07 / 0.15 | 0.06 / 0.38 | 0.10 / 0.79 |
| 0.99-0.995 | 20 | 0.06 / 0.12 | 0.14 / 0.38 | 0.10 / 0.69 |
| 0.98-0.99 | 12 | 0.09 / 0.25 | 0.20 / 0.47 | 0.20 / 0.70 |
| 0.95-0.98 | 33 | 0.11 / 0.21 | 0.37 / 0.79 | 0.43 / 1.26 |

- The transition density error grows with the missing weight (Spearman +0.8) without a step: no
  threshold separates good from bad pictures. The EDD error hardly follows the sum (+0.3 to +0.4).
- Full TD-DFT (Gaussian): the default log prints almost no de-excitation Y; about half the
  transition density error comes from them, which the sum of X^2 does not see.
- d_CT: median difference 5-12 pm, up to 100-250 pm on some states (push-pull n = 6).

Options presented to the maintainer: (A) keep 0.99; (B) raise it to 0.999, which warns on every
ORCA log and about 90 % of the Gaussian ones printed by default, so the same as (C) with a number
that cannot be justified; (C) replace the threshold by one note per log printed by default.

## Decision

Option A (Thomas Cauchy, 08/12/2026): the threshold stays at 0.99, with the warning listing the
states below it. In addition the computational details give, for each log with amplitudes, the
printing cutoff read from its input (Gaussian `IOp(9/40=N)`: |c| > 10^-N, default 0.1; ORCA
`tprint`: weight c^2 above it, default 0.01), so that the reader knows how complete the amplitudes
of every log are.

## Revision of 10/12/2026: the norm is sum X^2 - sum Y^2

Full TD-DFT is normalized as sum (X^2 - Y^2) = 1, so a complete set of X sums to 1 + sum Y^2 > 1 and
sum X^2 hid missing X: 4 of the 33 Gaussian states called complete missed more than 0.01 of X weight
(push-pull n = 6 S4 0.032, O2 S6 0.026). With every amplitude printed, sum X^2 - sum Y^2 = 0.9995-1.0000
on the 100 states of the study (H2CO TD_full: 1.0000 for every state, against 1.0020-1.0155 for sum X^2).
Decision of Thomas Cauchy: the completeness is sum X^2 - sum Y^2 over the printed amplitudes (sum X^2 when
none is printed, exactly in TDA), for the warning, the status of the sections, the JSON export and the NTO
(commits 77b4fe5, e67239d). The threshold stays 0.99.

## Revision of 14/12/2026: two printing cutoffs for Gaussian full TD-DFT

The de-excitations Y that the log does not print still escape the norm, and with the default cutoff
almost none is printed. Measured on 65 states of 7 Gaussian 09 logs printed with IOp(9/40=4), truncated
as Gaussian prints ([study](../../studies/2026-12-14-full-tddft-printing-cutoff/README.md)); relative L2
error, median / maximum:

| cutoff | transition density | density difference | abs dLambda max | abs d d_CT max | NTO weight of pair 1, max |
|---|---|---|---|---|---|
| 0.001 (IOp(9/40=3)) | 0.034 / 0.25 | 0.002 / 0.008 | 0.0012 | 1.2 pm | 0.004 |
| 0.1 (default) | 0.25 / 1.26 | 0.09 / 0.28 | 0.032 | 248 pm | 0.11 |

At 0.001 the transition density stays off on large molecules (13-25 % for every state of the push-pull
n = 6): thousands of amplitudes between 1e-4 and 1e-3, negligible in weight, add linearly in it.

Decision of Thomas Cauchy, for a Gaussian log whose method, as cclib reads it, has de-excitations (TD-DFT,
RPA): above 1e-3 the density differences, Lambda, d_CT, q_CT and the NTO are "approximate"; above 1e-4 the
transition densities (where they are drawn). Two thresholds, so that values almost exact at 1e-3 are not
called approximate. The status of the excited states, NTO and emission sections gives the reason; the
captions of the transition densities and the NTO paragraph say "Amplitudes below <cutoff> not printed:
approximate shapes; for more resilient results print in Gaussian every amplitude with IOp(9/40=4)",
<cutoff> being the one found in the log. Not adopted: a note "Y not printed" in the computational details
(Gaussian prints Y above the cutoff like X, and the cutoff is already given there). The method is the one
cclib reads in the output (metadata `excited_states_method`), not a reading of the route by QuChemReport
(Thomas Cauchy); the cutoff itself stays read from the input echo that cclib stores (decision of 08/12,
confirmed 14/12). Commit 79e51fa.

## Revision of 14/12/2026 (part 2): TDA and ORCA

Without de-excitations the truncated X alone still miss weight in the transition density. Measured on ORCA
7.0 TDA (45 states, reference `tprint 1e-10`), Gaussian 09 TDA (25 states, reference IOp(9/40=5), which
Gaussian 09 TDA prints down to 1e-4 only) and the residual of IOp(9/40=4) in Gaussian full TD-DFT (push-pull
n = 6 against IOp(9/40=5)) ([study, part 2](../../studies/2026-12-14-full-tddft-printing-cutoff/tda/FINDINGS.md));
relative L2 error, median / maximum:

| group | cutoff abs c | transition density | density difference | abs d d_CT max | NTO weight of pair 1, max |
|---|---|---|---|---|---|
| ORCA TDA | 0.1 (default tprint 0.01) | 0.28 / 0.65 | 0.072 / 0.23 | 161 pm | 0.032 |
| | 1e-3 (tprint 1e-6) | 0.017 / 0.15 | 0.001 / 0.007 | 0.38 pm | 0.0005 |
| | 1e-4 (tprint 1e-8) | 0.0015 / 0.013 | 0.0001 / 0.0007 | 0.03 pm | 0.0000 |
| Gaussian TDA | 1e-3 (IOp(9/40=3)) | 0.017 / 0.16 | 0.0015 / 0.009 | 0.81 pm | 0.0008 |
| Gaussian full TD-DFT, push-pull n = 6 | 1e-4 (IOp(9/40=4)) | 0.014 / 0.035 | 0.0006 / 0.0011 | 0.11 pm | 0.0001 |

TDA behaves as full TD-DFT: the same two thresholds hold. ORCA applies `tprint` to the weight c^2 (checked
with ORCA 7.0: `tprint 1e-6` prints |c| down to 1.0e-3), so the `tprint 1e-6` that the report advised gives
approximate transition densities on medium and large molecules.

Decision of Thomas Cauchy: the two thresholds (|c| above 1e-3: values and NTO approximate; above 1e-4:
transition densities approximate, where drawn) apply to every log whose printing cutoff is read, whatever
the method, compared on |c| (ORCA: |c| = sqrt(tprint)). The test on the method read by cclib
(`scanlog.full_tddft`) is removed. The sentence of the captions and NTO paragraphs names the program and its
quantity: "Amplitudes of weight below 0.01 not printed: approximate shapes; for more resilient results print
in ORCA every amplitude with tprint 1e-8 in the %tddft block" (ORCA wording approved by Thomas Cauchy). The
report, the manual and the docs advise `tprint 1e-8` instead of `1e-6`. IOp(9/40=4) stays the advice for
Gaussian (residual at most 3.5 % on the transition density). ORCA without TDA gives weights without signed
amplitudes: `checked_print_cutoff` returns no cutoff for them, and no limit applies. Commit ebe43f6.

## When to reconsider

- A program whose default printing differs (Q-Chem, Turbomole, ORCA 7 full TD-DFT once cclib reads
  its X and Y).
- If the report draws pictures for which the transition density error matters more (e.g. a
  quantitative use of the transition density beyond its picture).
- Gaussian TDA below 1e-4 is not measured (Gaussian 09 does not print it); a later Gaussian version that
  prints it would give the residual of IOp(9/40=4) in TDA.

## References

- Gaussian manual, "Overlay 9" (https://gaussian.com/?p=3309, G16 Rev. C.01, read 08/12/2026): IOp(9/40)
  "L913, L914: Threshold for printing eigenvector components", 0 -> ITHR = 1, N -> ITHR = N, threshold
  10^-ITHR (default 0.1). The logs of the study are Gaussian 09 D.01 and agree (N = 4: amplitudes down to
  0.0001; default: smallest 0.1001).
- ORCA 6.1 manual, "Excited States via RPA, CIS, TD-DFT and SF-TDA"
  (https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/tddft.html, read 08/12/2026):
  "TPrint 0.0001 # cut-off for the wave function printing, default= 0.01". The manual does not say whether
  the cutoff applies to the coefficient or to its square: its prose says "coefficients smaller than 0.01
  are omitted", its SF-CIS example "the weight of the individual excitations are printed if larger than
  1.0e-02" (weight = c^2). The ORCA 6.1 logs of the study decide for the weight: by default the smallest
  printed |c| is 0.101 (c^2 0.0102), no |c| between 0.01 and 0.1; with tprint 1e-6, |c| down to 0.0010.
