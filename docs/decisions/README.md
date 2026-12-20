# Decision records

One file per decision that is not obvious from the code: `<yyyy-mm-dd>-<topic>.md`. The code
keeps the decision, the key number and the date in a short comment, with a link to the file.

A record is never rewritten. When a decision changes, a new record says which one it
replaces, and the old one gets a line `Superseded by <file>` at the top.

## Template

```markdown
# <Title>

- Date: yyyy-mm-dd
- Status: accepted | superseded by <file>
- Kind: presentation | science | calibration (see CONTRIBUTING.md)
- Code: <module.function>, <constant>
- Study: studies/<folder> (if a calibration)

## Problem
What was observed, on which molecules or logs.

## Options
Each option considered, with its measurements.

## Decision
What was chosen, by whom, and the key numbers.

## When to reconsider
What would make this choice wrong (new program, new kind of molecule...).

## References
Literature, with DOI and verification status.
```

## Records

- [2026-11-28-full-review.md](2026-11-28-full-review.md): findings of the full review of the code (1.1 to 3.5) and the
  commits that fixed them.
- [2026-12-04-solvent-consistency.md](2026-12-04-solvent-consistency.md): log files computed in
  different media (`quality_control.checks.solvent`).
- [2026-12-08-isovalues.md](2026-12-08-isovalues.md): iso-values of the 3D pictures
  (`output.isovalues`).
- [2026-12-08-amplitude-threshold.md](2026-12-08-amplitude-threshold.md): completeness warning of
  the printed excitation amplitudes kept at 0.99 (`nto.X_NORM_COMPLETE_THRESHOLD`).
- [2026-12-10-grid-reduction.md](2026-12-10-grid-reduction.md): grid reduction of the 3D pictures
  kept at 2 (MO, MEP, NTO) and 1 (densities) (`output.image_grid_reduction`, `_sensitive`).
- [2026-12-14-basis-set-check.md](2026-12-14-basis-set-check.md): basis sets of the log files compared.
- [2026-12-14-level-of-theory.md](2026-12-14-level-of-theory.md): level of theory of the log files compared, also
  without a functional.
- [2026-12-20-reference-roles.md](2026-12-20-reference-roles.md): the reference chosen per role (energy zero,
  zero-point energy, spin, ions, pictures, geometry); tolerance of equivalent ground-state logs, 1e-6 hartree.

The decisions taken before 2026-12-04 are described in the code comments; moving their long
descriptions here is a step of the review plan.
