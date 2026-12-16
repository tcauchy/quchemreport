# Plan: portable snapshot comparison (point 4), 11/12/2026 — awaiting Thomas on two questions

Approved 10/12/2026 (Thomas Cauchy): two modes, strict by default (unchanged: exact, cluster);
portable = numbers rtol 1e-9, array summaries 1e-9, report.tex without provenance, PNG <= 2 % of the
pixels differing. Second pixel criterion ("one pixel > 64/255") NOT adopted.
Before coding, two points the approval does not settle.

## Question 1: "rtol 1e-9" alone fails on the Debian run; proposed reading
Measured on the Debian 13 dumps of 9e549c1 (point_debian13), values.json cluster vs office:
o2_g09 277 numbers differ, hcfclbr_g09 294. With |a - b| <= 1e-9 * max(|a|, |b|), many fail although
they are rounding noise: quantities zero by symmetry (grid dipole of a forbidden transition
1.2e-19 vs -6.3e-20, relative 1.5), sums of grids that integrate to zero (transition density sum
6e-16 vs -7e-16). An absolute tolerance cannot be global: units run from ~1 (bohr, hartree) to
1e-40 (rotatory strengths, cgs).
Proposed (tested, scratch scripts in point_tolerance/tools after approval):
- a number differs when |a - b| > 1e-9 * scale, scale = largest |value| of the same quantity in
  the 12 reference snapshots (the path with its list indices replaced by [*], e.g.
  excited_states.transition_dipoles[*][*].grid[*]); for the sum of a grid summary, the scale is
  its abs_sum (the sum of |values| of that grid).
- result on the Debian dumps: hcfclbr 0 of 294 fail; o2 6 of 277 fail, all the noise centre of T3
  (transition_dipoles[2][2].centre and ES_densities[2][2].centre, 4e-4 to 1e-3 of the scale): the
  defect fixed by 477f2c7 (the centre is now the centroid, exact). The rule catches the one real
  problem the Debian run showed, and nothing else.
- margin: the largest passing noise is 2.7e-13 of its scale (Fukui dual descriptor minimum), more
  than three orders below 1e-9. With the scale of one case only (not the 12), 4 more numbers fail:
  the forbidden S1 emission dipole of O2 (5e-14), whose whole quantity is noise in that case.
- sha256 of grids: not compared in portable mode (bit-level); their sum, abs_sum, min, max are.

## Question 2: where the reference pictures live
The snapshots keep only the sha256 of each PNG: the 2 % rule needs the reference pictures. Size
of one regeneration of the 12 cases: 383 PNG, 15.8 MB (hcfclbr_g09 4.9 MB). PNG files do not
delta-compress: every regeneration that touches pictures adds its size to the git history
(.git is 72 MB today; 23 commits changed files.json since the snapshots were created, e68828c, 28/11).
- A. In git (tests/snapshots/<case>/pictures/): simplest; history grows by up to 16 MB per regen.
- B. Outside git (recommended): at each regeneration, an archive of the pictures named after the
  regen commit (as quchemreport_references_cluster_o2_hcfclbr_9e549c1.tar.gz), its sha256 written
  in tests/snapshots/pictures.json; kept on the cluster and attached to a GitHub release for
  outside installs. Portable mode takes its path from QUCHEMREPORT_SNAPSHOT_PICTURES; without it,
  the pixel comparison is skipped and the test says so (numbers and report.tex still compared).
- C. No pixel comparison in portable mode: PNG hash differences listed as information only.


### Measured 11/12/2026 (after Thomas asked how a new machine would check with B)
Git stores only the pictures that change. Over the 23 commits that changed files.json since e68828c:
832 PNG versions in all (287 at the creation, 545 in the 22 regenerations since, 0 to 222 each);
mean PNG 41 kB -> about 34 MB for the whole audit (about 1 MB per regeneration after the creation),
not 16 MB per regeneration. With A, a plain clone checks the pictures offline with nothing to fetch and
no extra step at regeneration; with B, a new machine must download the archive of the matching regen
(network, a release to publish at each regen, a risk of mismatch). Recommendation revised: A.

## Unchanged in both modes
report.tex without provenance (exact: the Debian run printed the same values at their precision);
text files (spectra) exact (identical on Debian); results.json: derived from values, its hash not
compared in portable mode (its numbers are compared through values.json); POV-Ray as now.

## Commits (after approval), kind [refactor] (tests only, no result changes)
1. tests/snapshot.py: compare(..., mode="strict" | "portable"), the scale rule, the mode from
   QUCHEMREPORT_SNAPSHOT_MODE (strict by default; QUCHEMREPORT_SNAPSHOT_IGNORE_ENV kept); unit tests
   on the Debian values (a pair that passes, the T3 centre that fails) with small JSON extracts.
2. pictures according to question 2 (+ pixcmp in tests, 2 % rule), tests/README.md.
Checks: strict mode unchanged on the 12 cases (slow); portable mode on the office dumps (o2 at 9e549c1
must fail on the T3 centre only, hcfclbr must pass).

## Decisions of Thomas Cauchy, 11/12/2026
- Rule 1 approved ("Rule 1 ok"; cost measured 3 s per case).
- Pictures: neither A nor B. Thomas: "We will not store every generation, we want reference
  pictures": branch snapshot-pictures with ONE commit, replaced at each regeneration (amend + force push of
  that branch only, each push with his approval); files.json of master holds the sha256 of each reference
  PNG, so the test checks that the fetched pictures are those of the current snapshot. Approved: "yes,
  branch snapshot-pictures, go ahead".
