# Expected snapshot differences, TDIP centre (written 10/12/2026, BEFORE any run)

Checked against the snapshots of a20f482 (tests/snapshots), the 12 cases, each commit in its own
frozen worktree (check_tdip.py: every value difference, file hashes, report.tex diff).

## a051f6b [refactor] zero_field
- 12 cases: 0 value difference, 0 file difference, report.tex identical.

## 477f2c7 [science] centre of a zero transition density
- o2_g09 only:
  - values: exactly 2 differences, `derived.excited_states.ES_densities[2][2].centre` and
    `derived.excited_states.transition_dipoles[2][2].centre`, new value (0, 0, 0) to rounding
    (|v| < 1e-12 bohr); old (-6.58e-4, -6.58e-4, 0.15556).
  - files: img-log3-TDIP-T3.png (sphere at the bond middle; no _cam2 for a forbidden state:
    dipole_views adds a second view only for an arrow along the line of sight) and
    o2_g09_results.json (the T3 centre) if the JSON export carries the centre; nothing else.
  - report.tex identical.
- 11 other cases: 0 / 0 / identical.

## a992618 [presentation] caption
- As 477f2c7, plus o2_g09 report.tex: one line changes, the transition density caption, ending
  "e.g. by symmetry; its sphere is drawn at the centroid of the atoms." Nothing else in report.tex.
- 11 other cases: report.tex identical.
