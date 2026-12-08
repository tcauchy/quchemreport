# Completeness threshold of the printed excitation amplitudes

- Date: 2026-12-08
- Status: accepted
- Kind: calibration (see CONTRIBUTING.md): the threshold is kept, and the printing cutoff of each
  log is shown (presentation)
- Code: `nto.X_NORM_COMPLETE_THRESHOLD` (0.99), `excited_states.incomplete_amplitudes_warning`
- Study: [studies/2026-12-08-amplitude-completeness](../../studies/2026-12-08-amplitude-completeness/README.md)

## Problem

The density differences (EDD), transition densities and NTO of the excited states are built from
the excitation amplitudes printed in the log. Gaussian prints by default the amplitudes |c| > 0.1,
ORCA the configurations of weight c^2 > 0.01 (`tprint`); the others are missing. The report warns
when the sum of the printed X^2 of a state is below 0.99. On O2 (ORCA 6.1, T3) a state whose
transition density is zero by symmetry was drawn with a residual of 5 % of the other states, its
sum being 0.995: no warning (known error AMP1, docs/known_errors.md). Should the threshold be raised?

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

## When to reconsider

- A program whose default printing differs (Q-Chem, Turbomole, ORCA 7 full TD-DFT once cclib reads
  its X and Y).
- If the report draws pictures for which the transition density error matters more (e.g. a
  quantitative use of the transition density beyond its picture).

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
