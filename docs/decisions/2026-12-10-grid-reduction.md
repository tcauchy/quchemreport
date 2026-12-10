# Grid reduction of the 3D pictures

- Date: 2026-12-10
- Status: accepted
- Kind: calibration (see CONTRIBUTING.md); defaults unchanged, documented
- Code: YAML `output.image_grid_reduction` and `output.image_grid_reduction_sensitive`
  (`config.py`), `data_enrichment.isovalues.PICTURE_GRID`, `visualization_engine.scene_3d._reduced_grid`
- Study: [studies/2026-12-09-grid-reduction](../../studies/2026-12-09-grid-reduction/README.md)

## Problem

The 3D pictures are drawn on every k-th point of the computation grid (0.075 bohr). The numerical
results always use the full grid; only the pictures, and the iso-values computed on the points
drawn, depend on k. The defaults, k = 2 for the "smooth" pictures (MO, MEP, NTO) and k = 1 for the
"sensitive" ones (EDD, transition density, Fukui functions and dual descriptor), were set on
19/11/2026 from drawing times only. The pictures had never been compared, and the faceting that a
coarser grid gives had not been shown to the maintainer.

## Options

Every picture of four reports drawn at k = 1, 2 and 3 (H2CO, camphor, azulene, [6]helicene;
1200 px; code 6480c71). Share of the drawn pixels that differ from k = 1 (median over the pictures
of a kind, range over the molecules), and drawing time:

| Kind | k = 2 | k = 3 (maximum) | Drawing time k = 1 -> k = 2 |
|---|---|---|---|
| MEP | 0.1-0.2 % | 1.4 % | x1.2 to x2.2 |
| MO | 0.9-2.3 % | 10.7 % | x2.0 to x2.8 |
| NTO | 0.9-2.3 % | 12.8 % | x2.3 to x4.6 (azulene 369 -> 95 s, [6]helicene 428 -> 93 s) |
| EDD | 1.6-4.6 % | 14.6 % | x1.4 to x2.2 (with the transition densities) |
| transition density | 2.9-4.3 % | 16.6 % | (with the EDD) |
| Fukui functions | 3.1-4.6 % | 9.6 % | x1.7 to x2.3 |

What the boards show: MEP unchanged at any k. MO and NTO at k = 2 identical on the whole picture;
in a zoom at full resolution the small lobes are slightly angular. At k = 3 the small lobes become
polyhedral and some shapes change (azulene NTO of S13). The densities show facets on their small
lobes from k = 2. The NTO gain is the largest because their grids are computed at k
(`generate_visualization.output_nto_images`); the other kinds only draw values already computed.
Iso-values move by at most 1.83 % with k (captions unchanged at the precision printed).

Options: (1) keep 2 / 1; (2) everything at k = 1 (MO and MEP a few seconds more, NTO 4 to 5 min
more on azulene and [6]helicene); (3) a third category, MO and MEP at 1 and NTO at 2 (a new YAML
key); (4) densities at 2, rejected by the boards.

## Decision

Option 1, Thomas Cauchy, 10/12/2026: k = 2 for MO, MEP and NTO, k = 1 for EDD, transition density,
Fukui functions and dual descriptor stay the defaults. The manual (docs/configuration.md) gives the
measured gains, says that k = 3 is faster but shows facets, and advises k = 1 for every picture
(`image_grid_reduction: 1`) for a publication.

## When to reconsider

A faster way to compute the NTO grids (then k = 1 for the NTO costs little); a renderer or a
surface extraction that smooths the reduced grid; complaints about faceted MO in the reports.

## References

None: measurements of this study only.
