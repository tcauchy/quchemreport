# Expected snapshot differences, audit point E1 (written before running each check)

## Commit 1: iso-values computed in data_enrichment (`[refactor]`)

Against the snapshots of ae15bfc (12 cases), for every case:

- values.json: differences ONLY at the new fields of ComputedData, each one "absent / present" (the
  snapshot has no such key): `MODiagramsComputedData.isovalues`, `FukuiData.isovalue`,
  `ExcitedStateDensities.edd_isovalue` and `.transition_density_isovalue` ("0 OTHER").
  Where a field holds an Isovalue: an Isovalue object (value, mode, share, kind); else null.
- files.json: no difference (every PNG, spectrum and POV-Ray scene identical: an iso-value that
  changed would move the surfaces and change the pictures).
- report.tex: identical (the captions print the iso-value and the share of each picture).
- JSON export: identical (export_json lists its keys explicitly; the iso-values are not in it,
  commit 5).
- h2co_text: no picture; iso-values present in values.json where grids exist (computed even when
  the pictures are not drawn? to be read: compute flags of the text verbosity).
- h2co_nto: the NTO iso-values are still computed while drawing in this commit: the NTO pictures
  must be identical.

### Check of commit 1 (efeef9e, job array 62340, 09/12/2026)

All 12 cases as expected: exit 0, environment identical, 0 OTHER value difference, files.json identical (no file difference), report.tex identical.

| Case | New fields (absent / present) |
|---|---|
| acetone_orca | 5 |
| camphor_g09 | 23 |
| camphor_orca | 23 |
| h2co_nto | 21 |
| h2co_pov | 24 |
| h2co_si | 28 |
| h2co_text | 24 |
| hcfclbr_g09 | 44 |
| hcfclbr_orca | 44 |
| hcn_ts | 1 |
| o2_g09 | 27 |
| o2_orca | 27 |

h2co_text: 12 iso-values filled. The text verbosity still draws its pictures (28 PNG in the snapshot
files.json, except the NTO), so the iso-values are those of drawn pictures. FINDING (pre-existing, not
changed by E1): a text report draws 28 pictures it does not show; to present with commit 4 (manifest).

## Commit 2: iso-values of the NTO pictures in data_enrichment (`[refactor]`, b9a99b2)

Written 10/12/2026 before running. Against the snapshots of 6480c71 (12 cases):

- h2co_nto (the only case with NTO on): values.json differs ONLY at the new field
  `NTOPair.isovalues`, "absent / present", one per NTO pair drawn (16 pictures = 8 pairs, so 8
  differences); "0 OTHER". files.json identical (the 16 NTO PNG: same grid, same iso-values),
  report.tex identical (captions), JSON export identical (export_json lists pair_weights only).
- the 11 other cases: no difference at all (NTO off: nto_pairs empty, no new key).
- Log text only (not compared): "Duration of the iso-values of the NTO pictures" appears in the
  computations of h2co_nto; the NTO pictures stage is no longer timed when the NTO pictures are
  not drawn.

## Commit 3 (b6bc686), written 10/12/2026 before the run

Against the snapshots of 9b22edc, 12 cases (check_e1.py, NEW_FIELD = largest_rotatory_strength,
degenerate_groups, geometry_groups):
- every value difference is one of the 3 new fields, "absent / present"; 0 OTHER.
- geometry_groups: present in all 12 cases (computed for every report).
- largest_rotatory_strength: one entry per model; non-null for the logs with rotatory strengths
  (TD logs, optimized excited states with R).
- degenerate_groups: one entry per model; non-null where MO indexes were computed; non-empty groups
  in o2_g09 and o2_orca (pi pairs) and wherever degenerate orbitals are shown (e.g. hcn_ts if any).
- files (PNG, JSON export) identical; report.tex identical in all 12 cases.

## Commit 3b (e745caf), written 10/12/2026 before the run

Against the snapshots of 9b22edc, 12 cases (NEW_FIELD = the 3 of commit 3 + amplitude_norms):
- every value difference is one of the 4 new fields, "absent / present"; 0 OTHER.
- amplitude_norms: non-null for every log with excitation amplitudes (not hcn_ts, which has none).
- files (PNG, JSON export) identical; report.tex identical in all 12 cases (the incompleteness
  warnings and the section status unchanged).
The snapshot regeneration (one commit for 3 and 3b) is made in the frozen checkout of e745caf.

## Commit 4 (picture manifest), written 10/12/2026 before the run
[refactor] against the snapshots regenerated after the layout point (d43a1ac), 12 cases: 0 value
difference (the manifest is not in ComputedData), 0 file difference (the same pictures are drawn: the
record only lists them), report.tex identical in all 12 (every picture the report showed was written by
the pictures stage during the run; a picture shown only because it was on disk would disappear here).

## Commit 5a [science] null sum of squares without a finite amplitude (written 10/12/2026, before the run)
12 cases: 0 difference (no state of the 12 has only non-finite amplitudes: amplitude_norms scanned,
0 zero, 0 None; the finite sums are computed in the same order, bit-identical).

## Commit 5b [presentation] JSON export of the pictures and of the amplitude sums (written 10/12/2026, before the run)
12 cases: values.json identical; report.tex identical; files.json: only <name>_results.json differs (new
keys "pictures", "isovalue_rules", and "sum_x2_printed" in each excited state), in all 12 cases.
