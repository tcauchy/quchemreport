# Audit point E1 — computations out of the pictures and the report; picture manifest

Plan written 09/12/2026, read-only (code at 9e549c1, installed in /applis and on GitHub).
Nothing coded yet; every commit below waits for the maintainer's approval.

## 1. Finding, on the code of 9e549c1

The synthesis (06/12) listed: NTO grids computed in the pictures stage, `is_chiral` in the pictures,
degenerate partners, report reading the disk. Re-checked today:

| # | Where | What is computed outside data_enrichment | State at 9e549c1 |
|---|---|---|---|
| a | `visualization_engine/generate_visualization.py:713` `output_nto_images` | NTO hole/electron values on the grid (`orbitals_on_grid.nto_pair`), one pair at a time | still there |
| b | `visualization_engine/{wavefunction,excited_states,reactivity}.py` (`isovalue(...)` before every iso-surface) | the iso-value of each picture and the share of psi^2 or abs(f) it encloses, written in the captions | still there; returned to the report as a dict (`PictureIsovalues.pictures`); absent from `<name>_results.json` |
| c | `report_generator/wavefunction.py:310` `degenerate_note` | degenerate groups of the shown orbitals (`data_enrichment.wavefunction.degenerate_partners`, called from the report) | still there |
| d | `report_generator/excited_states.py:100` `chiroptical_note` | largest rotatory strength (`chiroptics.largest_rotatory_strength`, called from the report) | still there |
| e | `report_generator/molecule.py:243-257` | groups of models with the same geometry (max abs difference <= SAME_GEOMETRY_TOL) | still there |
| f | `is_chiral` in the pictures | — | gone: chirality is geometric and computed in data_enrichment since A3 (90e3c5f) |
| g | report tests the disk | 34 `os.path.isfile` in report_generator (excited_states 8, generate_report 8, wavefunction 6, molecule 5, optimized_excited_states 5, reactivity 1, layout 1) | of these, about 25 decide whether a picture or its second view (_cam2) is shown; the others are the .tex/.pdf/.log of pdflatex (stay) and `layout.content_box` reading pixels to crop (stays) |

Left out on purpose (presentation only: they sort or filter values already computed, no new number):
`frequencies.py:183-196` (IR lines above the display threshold, most intense line when none),
`reactivity.py:92` (order of the dual-descriptor table). To be moved only if the maintainer wants.

Coverage gap found while planning: none of the 11 reference reports (tests/snapshots) draws NTO
pictures (`natural_transition_orbitals.enabled` is false in all of them, the default). The NTO
pictures are only checked by `tests/test_real_calculations.py::test_orca_nto_from_the_td_orbitals`,
which tests that the images exist, not their content.

## 2. Why it matters

- Rule 6 of CLAUDE.md: every number is computed in data_enrichment. The iso-value and its share
  are numbers printed in the captions; they are computed while drawing and never reach the JSON
  export (B2): a reader of `<name>_results.json` cannot know at which iso-value a picture was drawn.
- E3 (`--from-computed`, rebuilding a report from the computed data) needs everything the report
  prints to be in ComputedData, and the list of pictures to be known without scanning the folder.
- The report decides what to show by the presence of files: a picture that failed to be written is
  silently absent, and the second view depends on a file test repeated in 25 places.

## 3. Proposed change: 5 commits, kind declared for each

0. `[refactor]` (tests only) **Reference case with NTO pictures**, before any code change, so that
   commits 2 and 4 are checked by the snapshots: `natural_transition_orbitals.enabled: true` in an
   existing case (h2co_si: Gaussian, 2 pairs max) — or a new case h2co_nto if the maintainer prefers
   not to touch an existing one. Snapshot of that case regenerated in this commit (tests only, no
   code changed: allowed by rule 8).
1. `[refactor]` **Iso-values in data_enrichment.** A function in `data_enrichment/isovalues.py`
   computes the Isovalue of every iso-surface picture (MO, Fukui, dual descriptor, EDD, transition
   density, optimized-state EDD) on the same reduced grid as the picture (same slicing as
   `scene_3d._reduced_grid`: every k-th point, k = reduction_smooth for MO/NTO, reduction_sensitive
   for the densities). Stored in ComputedData (`derived.pictures.isovalues`, picture name -> Isovalue).
   The drawing functions receive the Isovalue instead of calling `isovalue()`. Expected: identical
   floats (same arrays, same function), identical PNG, report.tex and JSON.
2. `[refactor]` **NTO grids in data_enrichment.** `orbitals_on_grid.nto_pair` called in
   `data_enrichment/excited_states.py` (on the reduced grid, as now: only those points are
   evaluated); the grids stored beside `NTOPair`; their iso-values by commit 1's function; the
   pictures stage only draws. Cost: the NTO grids of all pairs are held in memory together, instead
   of one pair at a time. Estimate from the reference grids (to be measured, not assumed): camphor_g09
   154 MiB per full array -> about 19 MiB per orbital with image_grid_reduction 2, so 38 MiB per pair,
   0.4 GB for 10 pairs. If the measurement is too high, alternative: data_enrichment exposes a lazy
   provider (computed on demand, value cached) — to decide on the numbers.
3. `[refactor]` **Report computations in data_enrichment** (c, d, e): degenerate groups of the
   shown orbitals, largest rotatory strength per log, groups of identical geometries; stored in
   ComputedData; the report only formats them. `tests/test_layers.py` extended: report_generator
   may import from data_enrichment only types and constants, not functions (checked by AST).
4. `[refactor]` **Picture manifest.** `generate_visualization` returns a `PictureManifest`
   (`data_enrichment` type, filled by the pictures stage): for each picture drawn, its file names
   (1 or 2 views), kind, log index, Isovalue when it has one. `PictureIsovalues.pictures` is
   replaced by it. The report asks the manifest (`manifest.views(name)`) instead of `os.path.isfile`
   at the ~25 places of section 1 g. A picture announced but not written on disk (pdflatex would
   fail) is checked once, at the end of the pictures stage, with an error naming the file.
5. `[presentation]` (optional, separate decision) **Iso-values in the JSON export**: a `pictures`
   block in `<name>_results.json` (file, kind, iso-value, mode, share). Changes the JSON of every
   reference case; snapshots regenerated in a following commit, as for B2.

## 4. Checks, for each commit

- Fast tests; slow tests (27) on a frozen worktree of the commit (`references/jobs/slow_in.slurm`).
- The 11 (12 with commit 0) reference cases: all values, PNG hashes, report.tex and JSON
  identical for commits 1-4 (refactor); the expected differences written before running, for 0 and 5.
- New tests: commit 1, isovalues from data_enrichment == isovalues returned by the old drawing
  path on a real log (h2co); commit 3, test_layers rule fails before, passes after; commit 4, a
  report whose manifest announces a missing picture stops with the file named; a stray old
  picture in the folder is no longer shown (it is not in the manifest).
- Commit 2: peak memory (`/usr/bin/time -v`, maximum resident set) of camphor_g09 with NTO on,
  before and after; numbers written in the commit message.

## 5. Risks

- Commit 2: higher peak memory (measured before deciding). Time moves from "the pictures" to
  "the computations" in quchemreport.log (log text only).
- Commit 4: a picture the report used to find on disk without the pictures stage announcing it
  would disappear: the snapshots (report.tex identical) catch it; text verbosity (h2co_text) checks
  that a report without pictures is unchanged.
- No value of any computation changes; no [science] commit in E1.

## 6. Rollback

Each commit reverts on its own (`git revert`), in reverse order. Nothing pushed or installed
without the maintainer's approval; /applis backup before installing, as usual.

## 7. Questions for the maintainer

1. Commit 0: NTO switched on in h2co_si, or a new case h2co_nto?
2. Commit 2: NTO grids stored (memory measured first) — or decide only after the measurement?
3. Section 1, left out: IR filter and dual-descriptor order stay in the report?
4. Commit 5 (iso-values in the JSON): now, after E1, or not at all?

## 8. Decisions of the maintainer (09/12/2026)

All four recommendations approved: (1) a new reference case h2co_nto, existing cases untouched;
(2) peak memory of the NTO grids measured before commit 2, decision on the numbers; (3) IR filter and
dual-descriptor order stay in the report; (4) iso-values in the JSON export after E1 (commit 5).

## 9. Commit 3, detailed on 10/12/2026 (code at 9b22edc), awaiting approval

Measured (AST + import of every `from quchemreport.data_enrichment ...` of report_generator):
2 functions called by the report, `chiroptics.largest_rotatory_strength` (excited_states.py:100,
chiroptical_note) and `wavefunction.degenerate_partners` (wavefunction.py:314, degenerate_note);
1 module imported whole, `mep_surface` (wavefunction.py:20, constants only: MEP_SURFACE_ISOVALUE,
PROMINENCE_MIN, EQUIVALENT_TOL); the rest are classes and constants. Plus one computation without
import: molecule.geometry_groups (coordinates compared within SAME_GEOMETRY_TOL = 5e-4 A).

Proposed (one [refactor] commit + snapshot regeneration commit):
- ExcitedStatesComputedData.largest_rotatory_strength[log_idx] (filled where compute_chirality runs);
  chiroptical_note reads it.
- MO_analysis.degenerate_groups[ref_id]: per spin, the groups (sorted indexes) of the shown orbitals
  that have degenerate partners; degenerate_note only names them (orbital_name, alpha/beta).
- derived geometry groups (indexes of the models sharing a geometry, reference group first), with
  SAME_GEOMETRY_TOL moved to data_enrichment beside the function (comment kept: 4 printed decimals);
  render of the coordinate tables reads them.
- wavefunction.py imports the 3 mep_surface constants by name.
- tests/test_layers.py: new rule, report_generator may import from data_enrichment classes and
  constants only (checked by importing each name: no function, no whole module); fails at 9b22edc
  (3 places), passes after.
Not in this commit: visualization_engine still calls isovalues.cutoffs (which sign has a surface),
isovalues.nto_pictures_drawn and orbitals_on_grid (NTO recomputed, decision of 10/12): drawing
decisions, left as they are unless the maintainer wants them in the rule too.
Expected: PNG, report.tex, JSON export identical in the 12 cases; values.json gains the new fields
(absent / present) in the cases that have them; regenerated in a separate commit.

## 10. Commit 4 (picture manifest), detailed on 10/12/2026 (code at e745caf), awaiting approval

Measured: 28 tests of the disk decide what the report shows (report_generator: wavefunction 7,
excited_states 10, molecule 5, optimized_excited_states 5, reactivity 1 lambda used for every Fukui
picture). They stay: generate_report 8 (.tex/.pdf/.aux/.log of pdflatex) and layout.content_box
(opens the PNG to crop it). generate_visualization returns only {file -> Isovalue} of the iso-surface
pictures (13 output_* functions; topology, dipole, MEP colour bar, spectra, SOC, POV-Ray pictures are
not reported at all). Its docstring is stale since b9a99b2 ("NTO iso-values still here").

Proposed ([refactor], then a snapshot regeneration commit only if values.json changes):
- utility_services: PictureManifest, one entry per picture drawn: name, files (1 or 2 views, _cam2),
  kind, log index, Isovalue or None; manifest.views(name) -> [] when not drawn.
- every output_* function returns its entries; generate_visualization returns the manifest; at the
  end of the pictures stage every announced file is checked on disk once (error naming the file).
- PictureIsovalues.pictures replaced by the manifest (the iso-value rules stay); the 28 disk tests of
  the report become manifest queries.
Expected: report.tex, PNG, JSON identical in the 12 cases (h2co_pov covers the POV-Ray pictures,
h2co_text the text verbosity, o2 the zero-field pictures). New tests: an announced picture missing
on disk stops with its name; a stray img-*.png in the folder is not shown.

Finding to decide with it (separate [presentation] commit if wanted): text verbosity draws 28
pictures (h2co_text) and its report shows 2 (topology, UV spectrum). Options: draw only what the
report shows (faster, fewer files), or keep the 26 others for the user (folder outputs).

## 11. Commit 5 (JSON export), detailed on 10/12/2026 (code at 370c4ce), awaiting approval

[presentation], changes <name>_results.json of every case (regeneration commit after):
- "pictures": one entry per picture of the manifest: file, views (1 or 2 files), and for an iso-surface
  picture kind, isovalue, mode (fixed, min_share, max_share, zero) and enclosed_share; "isovalue_rules":
  the rule of each kind (value, min_share, max_share). The JSON is written after the pictures stage
  (engine.py), so the manifest is passed to write_results_json.
- each excited state: "sum_x2_printed" (derived.excited_states.amplitude_norms, e745caf).

Measured for the decisions (real logs, sum over the printed amplitudes):
| log | state | sum X^2 | sum Y^2 | X^2 - Y^2 | printed |
|---|---|---:|---:|---:|---:|
| gaussian/h2co/TD_full (IOp(9/40=4), all) | S1..S4 | 1.0020..1.0155 | 0.0020..0.0155 | 1.0000 | 20-54 |
| gaussian/h2co/TD (default printing) | S1..S4 | 0.9994..0.9793 | (none printed) | | 1-2 |
| gaussian/o2/TD (UKS, default) | T1..T3 | 1.0111, 1.0111, 1.0054 | (none printed) | | 2 |
| orca6/h2co/TD_noTDA (NaN coefficients) | S1..S4 | 0.0000 | | | 1-2 |
a) Full TD-DFT is normalized as sum (X^2 - Y^2) = 1, so a complete set of X has sum X^2 = 1 + sum Y^2 > 1
   (H2CO all amplitudes: up to 1.0155). O2's 1.011 is that, not an error. Consequence (finding): the
   completeness criterion sum X^2 >= 0.99 (nto.X_NORM_COMPLETE_THRESHOLD) can be met with amplitudes
   missing when Y is not small; with Y printed, sum (X^2 - Y^2) would be the right measure. A [science]
   point of its own (after E1), not in commit 5.
b) ORCA without TDA: every coefficient NaN gives 0.0, read as "incomplete". Proposal: null (no
   amplitude to sum), in amplitude_norms itself; the report and section_status then skip such a state
   (they say "no coefficients" already). Check before: whether a snapshot or report lists such a state
   as incomplete today (none of the 12 cases is ORCA without TDA).
c) NTO sum_x2 (NaN -> null): unchanged, consistent with b).

### 11 a, corrected on 10/12/2026 (night)
Not a new finding: studies/2026-12-08-amplitude-completeness/FINDINGS.md 2 and 5 already found that sum X^2
printed can exceed 1 (O2 1.011, ferrocene 1.013), that the missing Y explain about half the transition
density error of Gaussian full TD-DFT, and that sum X^2 - sum Y^2 = 1 with every amplitude; the decision of
08/12 (option A, threshold 0.99 kept) was taken knowing it. Measured now from the study's 100 states: the
criterion (sum X^2 printed >= 0.99) calls 33/65 Gaussian states complete, of which 4 miss more than 0.01 of
X weight (push-pull n6 S4 0.032, rhoT error 0.69; O2 S6 0.026, 0.79; ferrocene S7 0.011, 0.06; HCFClBr S2
0.010, 0.20); ORCA TDA (Y = 0): 0/17. To present as a possible revision of the decision of 08/12, not
as an error.
