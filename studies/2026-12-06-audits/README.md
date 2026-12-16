# Audits of 06/12/2026 and the points opened since: the evidence cited by the code

Two audits of QuChemReport were made on 06/12/2026, by Codex (OpenAI) and by Claude (Anthropic) (points A to E), and a
third by Claude on 11/12/2026 (findings F-SCI, F-ENG, F-USE). Their findings, and the points found since, were studied
with Claude as a coding agent, each approved by Thomas Cauchy before any change. Each folder holds the scripts and
text results of one point.

- A **plan or a prediction keeps the text of its day** ("awaiting approval", "nothing coded yet"): predictions were
  written before the checks they announce. The table gives the commits that applied them.
- Logs, grids, pictures, reports and the run folders of the snapshot cases are not kept here (rebuilt by the
  scripts); paths are those of the maintainer's cluster. Papers are cited (docs/references.md), never copied.
- The maintainer's approvals, given in French, are translated.

| Folder | Point | Applied by |
|---|---|---|
| `point_E1/` | computations out of the pictures and the report; picture manifest; memory of the NTO grids | ae15bfc to f8afc54 |
| `point_E4/` | messages, names, code without tests; units of the data model measured on the logs | 25644a9 to 33508b2 |
| `point_memory/` | memory by stage of a large report ([6]helicene) | F-ENG-2, F-ENG-3 below |
| `point_debian13/` | same code on another machine (Debian 13): rounding-level differences; centre of a zero transition density | a051f6b, 477f2c7, a992618 |
| `point_tolerance/` | portable comparison of the snapshots: 2 % of the pixels | e718704 |
| `point_layout/` | `output.layout` instead of `output.verbosity` | 937fb9c to 237341a |
| `point_completeness/` | completeness of the printed amplitudes, sum X^2 - sum Y^2; Gaussian IOp(9/40) | 77b4fe5, e67239d, 79e51fa |
| `point_tda/` | the same for TDA and ORCA (`tprint`) | ebe43f6 |
| `point_basis/` | F-SCI-1: what the logs give to compare the basis sets | 5d80641 |
| `point_postscf/` | F-SCI-2, F-ENG-1: wavefunction methods, level of theory not read | bac7c66, 8152945, 37b37fa, f5dbd31 |
| `point_feng2/` | F-ENG-2: grids of the selected states only | 0ec9d8a |
| `point_feng3/` | F-ENG-3: threads and peak memory of a run (predictions) | 79a2410, c285508 |
| `point_fsci3/` | F-SCI-3: R(length) against R(velocity) in the CD and CPL spectra | 0164816, 389fdd0, b97c92a, ca57f0f, d86a213 |
| `ob1/` | known error OB1: ions of charge 3 or more (prediction) | bef07b4 |
| `known_error_1_15/` | known error 1.15: extrema of the MEP equidistant from several atoms | dfc1305 |
