# Grid reduction of the 3D pictures: k = 1, 2, 3 compared picture by picture

Study of 09-10/12/2026, asked by Thomas Cauchy ("le côté facetté ne m'a pas été proposé pour
validation"). The defaults `output.image_grid_reduction = 2` (MO, MEP, NTO: "smooth") and
`output.image_grid_reduction_sensitive = 1` (EDD, transition density, Fukui: "sensitive") were set on
19/11/2026 from drawing times only; the pictures were never compared. This study is the comparison.
Decision of the maintainer (10/12/2026): defaults kept, documented in
[docs/decisions/2026-12-10-grid-reduction.md](../../docs/decisions/2026-12-10-grid-reduction.md)
and docs/configuration.md.

## Contents

- `tools/`: `make_config.py` (YAML of one run: case and k), `run_case.py` (runs cli.py of a
  checkout, saves the iso-value of every picture and the times), `run.slurm` (one run on the
  cluster of the maintainer; its paths are those of that cluster), `compare.py` (pixel comparison
  and boards).
- `results/<case>.jsonl`: one line per picture: share of the pixels that differ from k = 1 at
  k = 2 and 3, iso-value and share enclosed at each k. `results/<case>_times.json`: computations,
  pictures and report times of each k. `results/durations.tsv`: every "Duration of the ..." line of
  the logs of the 12 runs (case, k, stage, seconds).
- `boards/<case>_<kind>.jpg`: JPEG copies (quality 80) of the PNG boards written by compare.py.
- The runs themselves (`runs/`, 429 MB: reports, pictures, logs) are not kept in the repository.

## Method

- Code 6480c71 (E1 commit 1 + regen), conda env /applis/conda_envs/quchemreport, 8 threads,
  nodes gn03 (all runs) and gn02 (helicene6 k = 2 and 3; same hardware, 104 cores).
- Pictures 1200 px (default of a user's report); the same k for both categories in one run
  (k = 1, 2, 3), so each kind of picture is seen at the three reductions.
- Cases (tools/make_config.py): h2co (tests/data, every section, NTO on), camphor (snapshot case
  camphor_g09), azulene (validation/azulene_complet), [6]helicene (validation/calculs_20261127,
  3 first states; its optimisation step has no MO coefficients and MEP_maps is off, so no MO/MEP
  pictures for it).
- Metric (tools/compare.py): share of the drawn pixels (non-white in either picture) that differ
  from k = 1 by more than 16/255 on a channel (smaller differences are the anti-aliasing of the same
  edge). Boards (boards/<case>_<kind>.jpg): the three pictures, then a 400 x 400 px crop at full
  resolution where k = 1 and k = 3 differ most.
- Raw results: results/<case>.jsonl (per picture), results/<case>_times.json.

## Pixels that differ from k = 1 (%, median and maximum over the pictures of a kind)

| Case | Kind | n | k=2 med | k=2 max | k=3 med | k=3 max |
|---|---|---|---|---|---|---|
| h2co | MO | 4 | 0.9 | 1.0 | 1.8 | 2.9 |
| camphor | MO | 8 | 2.3 | 4.1 | 4.8 | 10.7 |
| azulene | MO | 4 | 1.1 | 1.2 | 2.4 | 2.6 |
| h2co | NTO | 16 | 0.9 | 1.7 | 1.8 | 4.4 |
| camphor | NTO | 16 | 1.9 | 3.7 | 3.6 | 10.2 |
| azulene | NTO | 64 | 1.0 | 3.6 | 2.3 | 12.8 |
| helicene6 | NTO | 48 | 2.3 | 3.0 | 5.3 | 7.4 |
| h2co | MEP | 2 | 0.2 | 0.4 | 0.4 | 0.8 |
| camphor | MEP | 3 | 0.2 | 0.4 | 0.4 | 1.4 |
| azulene | MEP | 2 | 0.1 | 0.2 | 0.2 | 0.4 |
| h2co | EDD | 9 | 2.7 | 4.3 | 7.5 | 12.0 |
| camphor | EDD | 8 | 2.5 | 3.7 | 6.2 | 10.7 |
| azulene | EDD | 20 | 1.6 | 2.6 | 3.9 | 7.7 |
| helicene6 | EDD | 12 | 4.6 | 6.8 | 9.3 | 14.6 |
| h2co | transition density | 6 | 4.3 | 5.8 | 10.8 | 14.5 |
| camphor | transition density | 8 | 3.7 | 4.5 | 7.8 | 10.0 |
| azulene | transition density | 20 | 3.6 | 6.9 | 8.8 | 16.6 |
| helicene6 | transition density | 6 | 2.9 | 5.9 | 6.6 | 12.7 |
| h2co | Fukui | 3 | 3.1 | 3.1 | 6.6 | 8.9 |
| azulene | Fukui | 3 | 4.6 | 4.6 | 9.6 | 9.6 |

## What the boards show

- MEP: no visible difference at any k (the surface is a smooth density envelope).
- MO and NTO at k = 2 (current default): indistinguishable on the whole picture; in the full
  resolution crop, the small lobes are slightly angular (camphor HOMO-1 small lobe). Large lobes
  are unchanged. At k = 3 the small lobes become clearly polyhedral, and shapes start to change
  (azulene NTO S13 electron: the dimple of the blue lobe visibly larger, 12.8 % of the pixels).
  [6]helicene NTO: k = 2 and k = 3 indistinguishable even in the crop (lobes all of similar size).
- Densities (EDD, transition density, Fukui; current default k = 1): k = 2 gives visible facets on
  the small lobes (2-7 % of the pixels), k = 3 up to 17 % with spiky small lobes ([6]helicene
  transition density S1: the small central lobe is polyhedral at k = 2 and k = 3).
- The prediction "larger molecule = less faceting" was wrong: what matters is the number of small
  lobes, not the size of the molecule (camphor MO differ more than h2co MO).

## Iso-values

The iso-value is computed on the points that are drawn (data_enrichment.isovalues), so it moves
with k. Largest change from k = 1: 1.83 % (h2co transition density, rule min_share), all others
below 1 %; the enclosed share stays within 0.2 percentage point. The captions are not affected at
the precision printed.

## Drawing time (s, 8 threads; "pictures" = all 3D pictures of the report)

| Case | Grid (full) | k=1 pictures | k=2 pictures | k=3 pictures | k=1 report | k=2 report |
|---|---|---|---|---|---|---|
| h2co | 4.4 M points | 70 | 40 | 35 | 149 | 110 |
| camphor | 20.2 M | 124 | 56 | 45 | 489 | 464 |
| azulene | 11.6 M | 487 | 152 | 111 | 991 | 633 |
| [6]helicene | 36.3 M | 488 | 139 | 88 | 3999 | 3153 |

Each run applies its k to both categories, so the default (2, 1) itself was not run: its time lies
between the k = 1 and k = 2 columns. Report totals also include the computations, which do not
depend on k but on the node load (helicene6: 3503 s at k = 1 on gn03, 3007 s at k = 2 on gn02).

### Drawing time by kind of picture, k = 1 -> k = 2 (s, results/durations.tsv)

| Kind | h2co | camphor | azulene | [6]helicene |
|---|---|---|---|---|
| NTO | 32.4 -> 13.8 (x2.3) | 63.3 -> 21.5 (x2.9) | 369 -> 95 (x3.9) | 428 -> 93 (x4.6) |
| EDD + transition density | 18.7 -> 13.2 (x1.4) | 22.6 -> 13.5 (x1.7) | 97 -> 46 (x2.1) | 56 -> 25 (x2.2) |
| MO | 5.4 -> 2.7 (x2.0) | 15.4 -> 6.3 (x2.4) | 9.4 -> 3.4 (x2.8) | - |
| MEP | 3.2 -> 2.7 (x1.2) | 12.2 -> 5.6 (x2.2) | 3.8 -> 2.5 (x1.5) | - |
| Fukui | 4.0 -> 2.4 (x1.7) | - | 6.5 -> 2.8 (x2.3) | - |
| iso-values (computations) | 7.9 -> 0.7 | 16.5 -> 2.0 | 21.8 -> 2.7 | 26.8 -> 5.3 |

The NTO gain is the largest: their grids are computed on the reduced grid (generate_visualization.
output_nto_images), so k = 1 also evaluates each pair on 8 times more points; the other kinds only
draw values already on the full grid. The gain grows with the molecule (fixed cost of the 1200 px
render, scene and atoms weighs less). The MEP gains least (one iso-density surface, coloured).

## Options for the maintainer

1. Keep 2 / 1 (current). Densities on the full grid (facets visible at k = 2); MO/NTO at k = 2,
   difference visible only in a zoom on small lobes.
2. Smooth category to 1 (everything on the full grid). No faceting anywhere; MO and MEP cost a
   few seconds more, NTO 4 to 5 min more on azulene and [6]helicene (their grids are computed at k).
3. A third category (MO and MEP at 1, NTO at 2): a new YAML key.
4. Sensitive category to 2: rejected by the boards (visible facets on the densities).

## Decision (Thomas Cauchy, 10/12/2026)

Option 1: `image_grid_reduction: 2` (MO, MEP, NTO) and `image_grid_reduction_sensitive: 1` (EDD,
transition density, Fukui functions and dual descriptor) stay the defaults. The manual explains the
study and the measured gains, says that k = 3 is faster but shows facets, and advises k = 1 for
every picture of a publication.

## Side finding (documentation)

docs/configuration.md (line of `image_grid_reduction_sensitive`) lists "EDD, Fukui functions" but
the code (data_enrichment/isovalues.py PICTURE_GRID, visualization_engine/scene_3d.py) also puts the
transition density in the sensitive category. Fixed with the documentation of this
decision.
