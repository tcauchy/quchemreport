# Full review of the code, 27-28/11/2026: findings and what was done

- Date: 2026-11-28 (digest written 2026-12-16)
- Status: accepted, every step done
- Kind: one per commit, see the tables
- Code: the whole package, compared with 1f94dd4 (24/10/2025), the maintainer's last version before the sessions with an AI
- Study: studies/2026-11-28-review

Digest of the journal of the review, a working document that is not in the repository. The review was read-only, made
with Claude (Anthropic); from 28/11/2026 each point was presented to Thomas Cauchy, who approved, changed or refused
it before any commit. The numbers below (1.4, 2.7...) are those cited in the tests and the code.

## Wrong results, or risk of one

| # | Finding | Done |
|---|---|---|
| 1.1 | Total energy of double hybrids, MP2 and coupled cluster = SCF part only (ORCA B2PLYP, H2O: 64.5 mEh off); I, A and the CDFT indices followed | 82b3c58 [science], with a correction in cclib |
| 1.2 | Energy of an optimized excited state = that of the ground state at its geometry | 5506172 [science], f6d340c [presentation] |
| 1.3 | Transition table empty when the grids could not be computed | 231ea3f [presentation] |
| 1.4 | The report stopped when the Hirshfeld charges were in one log only | 2494961 [science] |
| 1.5 | Fukui functions from a single point in another orientation, without a message | d696c17 [science] |
| 1.6 | Unknown YAML keys ignored without a message | 49c89b7 (warning), then dbb8386 (stop) |
| 1.7 | Temporary folders never removed | b8ce014 [refactor] |
| 1.8 | Condensed Fukui tables missing when `CDFT_indices` was false | 639afc3 [presentation] |
| 1.9 | Excited-state pictures skipped for a log without rotatory strengths | b372985 [refactor] |
| 1.10 | Warning of incomplete amplitudes naming states that are not shown | 14aaac3 [presentation] |
| 1.11 | `logging.level: debug` without effect on LaTeX | ab281ef [refactor] |
| 1.12 | Charges of the anion and the cation reversed in the text of `example.yaml` | ec8c906 [refactor] |
| 1.13 | Latent risks: iso-value of the MEP caption, energies left in eV, S1 printed for a triplet | 8ac18ba [refactor], 4471f27 [presentation] |
| 1.14 | Noise of the ORCA rotatory strengths taken as chirality (acetone) | 90e3c5f [science]: chirality from the geometry |
| 1.15 | Nearest atom of an MEP extremum chosen by the last bits of the coordinates (O2) | dfc1305 [science] |

## Architecture and consistency

| # | Finding | Done |
|---|---|---|
| 2.1, 2.2 | Code in the wrong engine; packages that depend on each other | 465114d to 89148aa; the direction of the dependencies is tested |
| 2.3 | Settings in global variables: two reports of one process shared them | 3aa6e4b, cf38a03 |
| 2.4 | Files of 1000 to 3200 lines | eaca86e, 7dbbe09 (report), a0a078e (computations), cb74c1d (pictures), fddfe01 (grids) |
| 2.5 | Name of each picture rebuilt in two places | d9466f7, 354379a; manifest of the pictures 370c4ce |
| 2.6 | `sys.exit` and prints in every module | 4c08d7a, 6d367b2, e7aa9ce |
| 2.7 | LaTeX compiled with `--shell-escape`, its exit status ignored | 53c253f, 9e9005d |
| 3.1 | Constants written several times with different values | 59b5883 (moved), 46315dd (CODATA 2022), 020f6ff (thresholds) |
| 3.4, 3.5 | Options never read, dead code, orbkit | 39c1911, dbf0a70, 27ab2ca |

## Decisions of the maintainer that still apply

- One point at a time, presented in detail, approved before it is written.
- One kind of change per commit; moves and modifications in separate commits; no facade nor re-exported old names
  (nobody imports the functions of QuChemReport). `CONTRIBUTING.md` comes from this review.
- Short comments in the code (the decision, the key number, the date); long accounts in `docs/decisions/` and
  `studies/`.
- The spectra of GaussSum (GPL) were rewritten from the equations (7bc5742): no GPL-derived code is left.

## When to reconsider
Not a decision to change: a new finding gets its own record or a line in `docs/known_errors.md`.
