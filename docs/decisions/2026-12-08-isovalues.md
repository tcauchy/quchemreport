# Iso-values of the 3D pictures

- Date: 2026-12-08
- Status: accepted
- Kind: calibration (see CONTRIBUTING.md)
- Code: `data_enrichment.isovalues.isovalue`, `parameters.DEFAULT_ISOVALUES`,
  `parameters.ISOVALUE_TOLERANCE`, YAML `output.isovalues` (`config.Isovalues`)
- Study: [studies/2026-12-08-isovalues](../../studies/2026-12-08-isovalues/README.md)

## Problem

Until 08/12/2026 the iso-surfaces of the orbitals (MO, NTO) were drawn, for each sign
separately, at the value above which the largest values held 20 % of the sum of the values of
that sign; the density differences (EDD), transition densities, Fukui functions and dual
descriptor at 30 %. Two defects, measured on 442 pictures of 14 molecules (2 to 38 atoms):

- each sign got its own value, so the weaker sign was inflated (azulene EDD of S5:
  +0.00067 / -0.0087 e/bohr^3; H2CO LUMO+1: +0.139 / -0.080);
- a share of the sum of the values, not of the probability density, gave pictures that missed
  whole lobes (ferrocene EDD of S1: almost nothing beside Fe; push-pull H2N-CH=CH-NO2 EDD and
  transition density of S1: no lobe on the amine).

A fixed value, as used in most programs and papers, lets molecules be compared but depends on
their size: the share of psi^2 enclosed at 0.05 falls from 0.80 (push-pull n = 1) to 0.49
(n = 8), that of |f| of the Fukui functions at 0.0025 from 0.66 to 0.30; and diffuse orbitals
hold almost nothing above it (camphor LUMO+1: 9 % at 0.05, azulene NTO of S5 with diffuse
functions: 2 %).

## Options

Share of psi^2 (orbitals) or |f| (densities) enclosed at fixed values, all pictures
(`studies/2026-12-08-isovalues/analyse_20261208.txt`):

| kind (pictures) | value | minimum | 10th percentile | median |
|---|---|---|---|---|
| MO (60) | 0.03 | 0.42 | 0.75 | 0.86 |
| MO (60) | 0.05 | 0.09 | 0.50 | 0.74 |
| NTO (204) | 0.05 | 0.02 | 0.57 | 0.73 |
| EDD (78) | 0.001 | 0.49 | 0.68 | 0.87 |
| EDD (78) | 0.0025 | 0.32 | 0.43 | 0.75 |
| transition density (66) | 0.0025 | 0.00 | 0.39 | 0.68 |
| Fukui (22) | 0.0025 | 0.30 | 0.35 | 0.54 |

Options drawn on picture boards (7 molecules: H2CO, push-pull n = 1 and 8, ferrocene,
camphor, azulene, acetone; `boards_rules_A_B/`, `boards_rule_T/`):

1. Former rule (per sign, share of the sum): lobes missed, weak sign inflated (above).
2. Fixed values 0.05 / 0.0025 or 0.03 / 0.001 alone: diffuse orbitals nearly empty; 0.03 /
   0.001 bulky on small molecules (Fukui functions of H2CO and ferrocene merge into one blob).
3. Rule A, min(0.05 | 0.0025, iso-value enclosing 50 %), and rule B, min(0.03 | 0.001, 70 %):
   the share used only as a lower bound. Rejected by Thomas Cauchy on the boards: too many
   Rydberg lobes when the iso-value goes down (acetone LUMO+1 at 50 %), the atomic
   contributions can no longer be told apart; 0.0025 still too large for the densities of
   small molecules (ferrocene); 50-70 % of the transition densities hard to interpret.
4. Rule T (Thomas Cauchy): the fixed value bounded on both sides.

## Decision

Rule T, Thomas Cauchy, 08/12/2026. One common iso-value +/-c for both signs:

- orbitals (MO, NTO): c = 0.05 bohr^-3/2, unless it encloses less than 30 % or more than 80 %
  of psi^2; then the iso-value enclosing 30 % or 80 %;
- densities (EDD, transition density, Fukui functions, dual descriptor): c = 0.0025 e/bohr^3,
  unless it encloses less than 15 % or more than 50 % of |f|; then the iso-value enclosing 15 %
  or 50 %;
- a bound is applied only when its iso-value differs from the fixed value by more than 5 %
  (`ISOVALUE_TOLERANCE`): otherwise the caption would flag an invisible change (acetone LUMO+1
  0.0495, push-pull n = 8 HOMO 0.0498).

How often each case occurs in the study (pictures with a non-zero field):

| kind | lower bound | fixed value | upper bound |
|---|---|---|---|
| MO | 5 % | 65 % | 30 % |
| NTO | 2 % | 73 % | 25 % |
| EDD | 0 % | 15 % | 85 % |
| transition density | 2 % | 15 % | 83 % |
| Fukui | 0 % | 41 % | 59 % |
| dual descriptor | 0 % | 18 % | 82 % |

The densities of small and medium molecules are therefore drawn at the upper bound (50 % of
|f|), the fixed value 0.0025 applying from about 20 atoms (azulene, camphor, push-pull
n >= 4). Known limit, accepted by Thomas Cauchy after seeing it: where |f| is dominated by
compact regions, 50 % leaves out the weaker spread-out part (push-pull n = 1: the EDD of S1 at
0.021 shows only the NO2 group, the amine side of the charge transfer disappears; ferrocene EDD
of S1 at 0.023: only Fe). The values and bounds can be changed per kind in
`output.isovalues` (bounds 0 and 100: always the fixed value).

## When to reconsider

- Basis sets with diffuse functions on every atom, or anions: more orbitals at the lower bound.
- Systems larger than 40 atoms (not in the study): the fixed value encloses less and less; up
  to 38 atoms the lower bounds were reached only by diffuse orbitals (5 % of the MO, 2 % of the
  NTO pictures) and 2 % of the transition densities (azulene S5).
- Charge-transfer states of small push-pull molecules, if the missing donor side matters for
  the reports (raise `max_share` of EDD and transition_density).
- A field equal to zero by symmetry (transition density of O2 to T3, maximum 7e-17): the lower
  bound draws numerical noise, as the former rule did (separate point, after this one).

## References

The values 0.05 (orbitals) and 0.0025 (densities) were chosen by Thomas Cauchy from the boards,
not from a published convention. Common practice for orbital pictures (0.02-0.05 a.u.) is not
cited here: to be confirmed with a source if needed.
