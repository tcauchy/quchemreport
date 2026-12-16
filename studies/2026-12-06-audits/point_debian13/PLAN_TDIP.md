# Plan: centre of a zero transition density (TDIP picture of a forbidden transition)

Status: plan, awaiting the maintainer's approval (10/12/2026). Nothing changed in the code.

## 1. The error

`data_enrichment.transition_densities.ES_densities` gives each state a `centre`: the mean position
weighted by |rho_T| (bohr). `viz_transition_dipole` draws the arrow through it, or, for a forbidden
transition, the blue sphere (radius 0.45 bohr) at it; `fit_camera` frames every object, sphere included.

When rho_T is zero everywhere (below `parameters.ZERO_FIELD` = 1e-6, the test that already removes the
iso-surface of the TDEN picture, `data_enrichment.isovalues`), |rho_T| is rounding noise and so is its
centre. Only case among the 12 snapshot cases: O2, Gaussian 09, T3 (3Sigma_u+, zero by symmetry,
max |rho_T| 7e-17; studies/2026-12-08-zero-transition-density).

| O2 T3 centre (bohr) | x | y | z |
|---|---:|---:|---:|
| cluster (snapshot 9e549c1) | -6.58e-4 | -6.58e-4 | 0.15556 |
| Debian 13 office computer, same code | 4.37e-4 | 4.37e-4 | 0.15258 |
| T1 / T2 / T6 (non-zero rho_T), cluster | ~1e-5 | ~1e-5 | ~6e-17 |
| centroid of the two atoms (+/-0.601312 A on z) | 0 | 0 | 0 |

Proof (CONTRIBUTING 1.2, source 1: analytical result): O2 is D_inf_h; any centre defined by the
molecule lies on the bond axis at the inversion centre, (0, 0, 0) here, as the centres of T1, T2 and T6
do. The T3 sphere is drawn 0.156 bohr off it along the bond (about 16 px at ~105 px/bohr on the
300x300 picture, visible on point_debian13/cluster_tdip_T1_T2_T3.png), at a place that changes with the
machine. Consequence measured on 10/12: the camera follows the sphere, the whole TDIP-T3 picture shifts
by a fraction of a pixel between the cluster and the office (6580 pixels differ, max 128/255, the
largest of the 8 Debian differences; montage_cluster_office_diff.png).

## 2. The change: 3 commits (one kind each) + the regeneration commit

1. [refactor] `isovalues.zero_field(data)`, used by `isovalues.isovalue` (results identical, 12 cases).
2. [science] centre of a zero transition density = centroid of the atoms (+ test, known_errors.md).
3. [presentation] caption sentence (report.tex of o2_g09 only).
4. Regeneration of tests/snapshots/o2_g09 (separate commit, CLAUDE.md point 8).

Details:

Rule: when max |rho_T| < ZERO_FIELD (or the weights sum to 0, today's `np.zeros(3)` branch), the centre
is the centroid of the atoms (unweighted mean of the nuclear positions, bohr).

Why the centroid (to be written in the code comment): it is fixed by every operation of the point
group, so it is where symmetry puts the centre of any density, and it does not depend on the grid or on
the axes. Rejected: the centre of the bounding box of the atoms (depends on the orientation of the axes,
not on the symmetry); the centre of nuclear charge (mass-like weighting with no meaning for a density
that does not exist); no sphere at all (the picture would no longer say "forbidden", and the legend
"mu = 0 (forbidden)" would stand on a bare skeleton).

Code:
- `transition_densities.py`: a small function `density_centre(rho_T, X, Y, Z, geometry)` (geometry in
  bohr, `Wavefunction.geometry`, already built for the grid) replacing the 3 lines of the centre, with
  the comment (why, the O2 numbers above, the rejected alternatives).
- Zero-field test shared with `isovalues.isovalue`: a function `isovalues.zero_field(data) -> bool`
  used by both, so the picture without surface and the sphere at the centroid always go together
  (one definition of "zero").
- `computed_data.ExcitedStateDensities.centre` docstring: says what the centre is for a zero density.
- Caption (report_generator.excited_states, the `zero` sentence that already exists): add "the sphere
  is at the centroid of the atoms". The caption is part of the report; it changes only for reports with
  a zero transition density (o2_g09).
- `docs/known_errors.md`: entry for this error with its fixing commit (as for the other [science] fixes).
- Test on a real log (tests/data, O2 Gaussian 09 TD log already used by o2_g09): T3 centre equals the
  centroid within 1e-12 bohr; fails before (z = 0.156), passes after. Plus a synthetic unit test of
  `density_centre` (zero field -> centroid; non-zero field -> weighted mean unchanged).

Optimized excited states (`optimized_excited_states.py`) call the same `ES_densities`: covered as well;
no snapshot case has a zero emitting-state density.

## 3. Expected differences (written before the run, checked on the 12 cases)

- o2_g09 only: values.json.gz, 2 values: `derived/excited_states/ES_densities/2/2/centre` and
  `derived/excited_states/transition_dipoles/2/2/centre` -> (0, 0, 0) to rounding; PNG hash of
  `img-log3-TDIP-T3.png` (sphere at the bond middle); report.tex: the caption sentence of the transition
  density figure; o2_g09_results.json: the T3 centre.
- The 11 other cases: 0 difference (no zero transition density).
- Then: TDIP-T3 should no longer differ between cluster and office (to check with the Debian dumps: the
  office arrays rendered by rerender_with_office.py at the new commit).

Procedure as for E1: check array of the 12 cases on the frozen commit, regeneration commit of
tests/snapshots/o2_g09 (regen_cases.slurm + verify_regenerated.py), slow tests on the frozen regen
commit. Not pushed nor installed without approval.

## 4. Left out

- EDD-T3 (max 7/255), EDD-T1/T2, Fukui f+/f-, TDEN-T1 emission: real fields, rounding-level differences
  of the arrays crossing an iso-value; not a noise centre. Part of the tolerance decision (point 2).
- The noise grid dipole of T3 (~1e-20 e.bohr, "grid" in the dict): not drawn (dipole None), printed as
  zero; left as is.

## 5. Rollback

`git revert` of the regeneration commit, then of the [science] commit.
