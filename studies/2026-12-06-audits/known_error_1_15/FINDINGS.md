# Known error 1.15 (MEP extrema of a linear molecule): study of 15/12/2026

Approved by Thomas Cauchy on 15/12/2026. Script study.py, job 63397 (cn02, code d86a213, 376 s), results
study_63397.tsv. The O2 logs of the snapshots (gaussian/o2/OPT.log, orca6/o2/OPT_FREQ.out) translated by a
random vector (10 seeds per length: 1e-10, 1e-8, 1e-6, 1e-3, 0.03 bohr; plus the untranslated geometry), MEP
and extrema computed as the report does (MEP_on_grid at GRID_STEP 0.075 bohr, mep_surface_extrema,
merge_rings). A translation changes no physical value; the grid bounds are rounded to the bohr, so only the
place of the molecule on the grid changes.

## 1. The ring maximum at the waist is always found (the first half of 1.15 no longer occurs)
102 of 102 runs, both programs, every length. Values: g09 +5.687 kcal/mol, ORCA +7.998, identical to 1e-3
kcal/mol up to 1e-6 bohr; +-0.01 kcal/mol at 0.03 bohr (where the molecule falls on the grid, 0.4 grid step).
Every run gives the same 5 extrema (2 ring minima, 1 ring maximum at the waist, 2 polar maxima).
The miss recorded on 28/11 (o2_orca before step 3b) was with the code of that day; the extrema have since
been grouped by topological prominence (7c20505, 27/11) and the code of 15/12 does not reproduce it.

## 2. The nearest atom of the waist maximum is a coin toss
The waist ring is equidistant from both O atoms (distance 178-179 pm), and merge_rings takes np.argmin of two
equal distances: the label follows the last bits of the coordinates.
- o2_g09: atom 1 in 6, atom 2 in 4 of the 10 runs at EVERY length, 1e-10 bohr included (snapshot: N°1).
- o2_orca: atom 2 in 10/10 up to 1e-3 bohr, 7/10 at 0.03 bohr (snapshot: N°2).
The report prints "O (N°1)" or "O (N°2)" in the MEP extrema table, either being as true as the other. Nothing
else of the table changes between runs (values, distances, multiplicities).
Not measured: the same tie for non-linear molecules (e.g. a minimum above the centre of a ring, equidistant
from several atoms); it would follow from the same argmin in mep_surface_extrema.
